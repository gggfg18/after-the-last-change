"""Fixed-design power, not post-hoc power. Only the registered windows matter."""
import argparse
from decimal import Decimal as D, localcontext
import json
from binomial import critical, nulls, upper_tail
from preregister import ALPHA, MAX_N, design, encode, load_plan, require, save


def prob_c(t, clock="original"):
    # P(1 -> 3), start A. Nonzero decay rates are the two
    # roots of x^2 - (sum of rates)x + (ab*bc+ab*cb+ba*cb).
    t = D(t)
    if clock == "robust":
        root = D("8.36").sqrt()
        slow, fast = (D("7.6")-root)/2, (D("7.6")+root)/2
        return D(240)/247 * (1-(fast*(-slow*t).exp()-slow*(-fast*t).exp())/root)
    require(clock == "original", "unknown clock")
    return D(28)/30 * (1 - (45*(-2*t).exp() - 8*(-D("11.25")*t).exp())/37)


def three_state(short, long, clock="original"):
    with localcontext() as c:
        c.prec = 35
        return (1+prob_c(long, clock)-prob_c(short, clock))/2


def model(plan, clock="original"):
    a, b = plan["windows_s"]["short"]
    c, d = plan["windows_s"]["long"]
    return {
        "nominal": three_state("0.1", "2", clock),
        "window_low": three_state(b, c, clock),
        "window_high": three_state(a, d, clock),
    }


def criticals(n, bounds):
    cuts = {name: critical(n, p) for name, p in bounds.items()}
    cuts["both"] = max(cuts.values())
    return cuts


def powers(n, bounds, alternatives):
    cuts = criticals(n, bounds)
    results = {}
    for key, cutoff in cuts.items():
        row = {"critical_successes": cutoff, "power": {}}
        if key in bounds:
            row["type_I_at_null_upper"] = str(upper_tail(n, cutoff, bounds[key])[1])
        for name, p in alternatives.items():
            lo, hi = upper_tail(n, cutoff, p)
            row["power"][name] = [str(lo), str(hi)]
        results[key] = row
    return results


def grid(bounds, p1, goal, step, maximum):
    """First certified candidate in a fixed ascending grid. No monotone search."""
    require(0 < goal < 1 and 1 <= step <= maximum <= MAX_N, "invalid grid or goal")
    require(maximum//step <= 400 and (maximum//step)*maximum <= 12_000_000,
            "too many candidates for one grid; use a wider step")
    first = {"two_state": None, "over_91": None, "both": None}
    for n in range(step, maximum+1, step):
        cuts = criticals(n, bounds)
        for key, cutoff in cuts.items():
            if first[key] is not None:
                continue
            lo, _ = upper_tail(n, cutoff, p1)
            if lo >= goal:
                first[key] = {"n": n, "critical_successes": cutoff, "power_lower": str(lo)}
        if all(first.values()):
            break
    return first


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--plan", help="read sample size and time windows only")
    inputs.add_argument("--n", type=int)
    parser.add_argument("--short-window", nargs=2)
    parser.add_argument("--long-window", nargs=2)
    parser.add_argument("--clock", choices=("original", "robust"), default="original")
    parser.add_argument("--p1", help="override nominal power alternative for sample size search")
    parser.add_argument("--goal", default="0.90")
    parser.add_argument("--step", type=int, default=256)
    parser.add_argument("--max-n", type=int, default=32768)
    parser.add_argument("--out")
    args = parser.parse_args()
    try:
        if args.plan:
            require(not args.short_window and not args.long_window, "windows must come from plan")
            plan, _ = load_plan(args.plan)
        else:
            plan = design(args.n, "simulated", args.short_window or ["0.1", "0.1"],
                          args.long_window or ["2", "2"])
        alts = model(plan, args.clock)
        p = alts["nominal"]
        if args.p1 is not None:
            p = D(args.p1)
            require(p.is_finite() and 0 < p < 1, "expected 0<p1<1")
            alts["specified"] = p
        bounds = nulls(plan)
        result = {
            "n": plan["n"], "windows_s": plan["windows_s"], "alpha_each": str(ALPHA),
            "power_model": args.clock,
            "rates_AB_BA_BC_CB": [3,3,7,0.25] if args.clock == "original" else [3,0.5,4,0.1],
            "nulls": {k: str(v) for k, v in bounds.items()},
            "three_state_alternatives_rounded": {k: str(v) for k, v in alts.items()},
            "fixed_n": powers(plan["n"], bounds, alts),
            "search": {"step": args.step, "maximum": args.max_n, "goal": args.goal,
                       "p1": str(p), "first_qualifying_grid_point": grid(bounds, p, D(args.goal),
                                                                        args.step, args.max_n)},
            "notes": [
                "Clock A<->B<->C, initial state A. Explicit p1 overrides the grid search alternative.",
                "Power intervals enclose the binomial calculation at the displayed decimal alternatives.",
                "Both hypotheses use the same K, so joint rejection uses the larger cutoff.",
                "Null in a search means no qualifying grid point in range. This is not a minimum over all n."
            ]
        }
        if args.out:
            save(args.out, encode(result))
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

