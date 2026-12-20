"""One endpoint, passive RC cell. Standard Python 3.10+, SI throughout."""
import argparse
import csv
import math
from dataclasses import dataclass
from statistics import fmean

SHORT, LONG = 0.1, 2.0
THRESHOLD = 1.30
FIELDS = ("id,target_s,elapsed_s,supply_V,charge_s,reset_s,endpoint_V,"
          "rc_J,coil_J,other_J,notes").split(",")


def finite(x):
    x = float(x)
    if not math.isfinite(x):
        raise ValueError("expected a finite number")
    return x


def guess(endpoint):
    """The decoder has no access to timing metadata, trial number, or labels."""
    return SHORT if finite(endpoint) >= THRESHOLD else LONG


def parallel(*resistances):
    return 1 / sum(1 / r for r in resistances)


@dataclass(frozen=True)
class Cell:
    supply: float = 3.0
    rd: float = 680e3
    rc: float = 10e3
    rr: float = 10e3
    meter: float = 10e6
    leakage: float = math.inf
    c: float = 1e-6
    charge: float = .2
    reset: float = .2
    lag: float = .001
    dead: float = .001

    def __post_init__(self):
        for key, x in vars(self).items():
            if key == "leakage" and x == math.inf:
                continue
            if finite(x) < 0 or (x == 0 and key not in ("lag", "dead")):
                raise ValueError(f"invalid {key}")

    @property
    def rp(self):
        return parallel(self.rd, self.meter, self.leakage)

    @property
    def tau(self):
        return self.rp * self.c

    def run(self, wait, initial=0.0):
        """Start at charge closure. At the end, include a short dead time."""
        if finite(wait) < 0:
            raise ValueError("negative wait")
        initial = finite(initial)
        tc = parallel(self.rc, self.rp) * self.c
        tr = parallel(self.rr, self.rp) * self.c
        veq = self.supply * self.rp / (self.rc + self.rp)
        v0 = veq + (initial - veq) * math.exp(-self.charge / tc)
        sample = v0 * math.exp(-wait / self.tau)
        before_reset = sample * math.exp(-self.lag / self.tau)
        after_reset = before_reset * math.exp(-self.reset / tr)
        end = after_reset * math.exp(-self.dead / self.tau)

        # Integral of (a+b*exp(-t/tau))^2 over [0,t], in V^2 s.
        def square(a, b, tau, t):
            return (a*a*t - 2*a*b*tau*math.expm1(-t/tau)
                    - b*b*tau/2*math.expm1(-2*t/tau))

        source = self.supply / self.rc * (
            (self.supply - veq) * self.charge
            + (initial - veq) * tc * math.expm1(-self.charge / tc))
        charge_loss = square(self.supply-veq, veq-initial, tc, self.charge)/self.rc
        reset_sq = square(0, before_reset, tr, self.reset)
        reset_loss = reset_sq / self.rr
        v2dt = (square(veq, initial-veq, tc, self.charge)
                + square(0, v0, self.tau, wait+self.lag)
                + reset_sq + square(0, after_reset, self.tau, self.dead))
        losses = dict(Rc=charge_loss, Rd=v2dt/self.rd, meter=v2dt/self.meter,
                      leakage=v2dt/self.leakage, Rr=reset_loss)
        delta_u = 0.5 * self.c * (end**2 - initial**2)
        return dict(start=v0, endpoint=sample, after_reset=after_reset, end=end,
                    source=source, stored=0.5*self.c*v0**2, losses=losses,
                    balance=source-sum(losses.values())-delta_u,
                    duration=self.charge+wait+self.lag+self.reset+self.dead)


def limits():
    """Conservative analytic bounds on the design box. No Monte Carlo."""
    rp_lo = parallel(680e3*.99, 9e6, 10e6)
    rp_hi = parallel(680e3*1.01, 11e6)
    rc_lo, rc_hi = 9900, 10100
    c_lo, c_hi = .9e-6, 1.11e-6
    tau_lo, tau_hi = c_lo*rp_lo, c_hi*rp_hi
    slow_charge = parallel(rc_hi, rp_hi)*c_hi
    gain_lo, gain_hi = rp_lo/(rc_hi+rp_lo), rp_hi/(rc_lo+rp_hi)
    eq_lo, eq_hi = 2.7*gain_lo, 3.3*gain_hi
    attained = -math.expm1(-.18/slow_charge)
    vmin = eq_lo - (eq_hi+.020)*(1-attained)
    vmax = eq_hi
    # Energy splits into a steady current and a decaying transient.
    e_lo = 2.7**2*.18/(rc_hi+rp_hi) + 2.7*gain_lo*c_lo*(eq_lo-.020)*attained
    e_hi = 3.3**2*.22/(rc_lo+rp_lo) + 3.3*gain_hi*c_hi*(eq_hi+.020)
    result = {"tau_s": (tau_lo, tau_hi), "charged_V": (vmin, vmax),
              "source_uJ": (e_lo*1e6, e_hi*1e6)}
    for wait, key in [(SHORT, "short_V"), (LONG, "long_V")]:
        result[key] = (vmin*math.exp(-(wait+.020)/tau_lo)-.100,
                       vmax*math.exp(-(wait-.020)/tau_hi)+.100)
    return result


def score(stream):
    """Blind decision is a function of voltage alone. Score after unblinding."""
    rows = csv.DictReader(stream)
    if rows.fieldnames != FIELDS:
        raise ValueError("expected header from trials.csv")
    ids, counts, correct, invalid, energy = set(), {SHORT: 0, LONG: 0}, 0, [], []
    for i, row in enumerate(rows, 2):
        if None in row or None in row.values() or not row["id"].strip() or row["id"].strip() in ids:
            raise ValueError(f"line {i}: missing/duplicate ID or malformed fields")
        ids.add(row["id"].strip())
        target = finite(row["target_s"])
        if target not in counts:
            raise ValueError(f"line {i}: expected 0.1 or 2.0")
        counts[target] += 1
        try:
            v = finite(row["endpoint_V"])
            correct += int(guess(v) == target)
            lo, hi = limits()["short_V" if target == SHORT else "long_V"]
            valid = (lo <= v <= hi and 2.7 <= finite(row["supply_V"]) <= 3.3
                     and .18 <= finite(row["charge_s"]) <= .22
                     and .18 <= finite(row["reset_s"]) <= .22
                     and abs(finite(row["elapsed_s"])-target) <= .020000000001)
        except ValueError:
            valid = False
        if not valid:
            invalid.append(row["id"])
        fields = [row[k].strip() for k in ("rc_J", "coil_J", "other_J")]
        if all(fields):
            terms = list(map(finite, fields))
            if min(terms) < 0:
                raise ValueError(f"line {i}: negative input energy")
            energy.append(sum(terms))
    n = len(ids)
    if not n:
        raise ValueError("empty template, no trials scored")
    ok = (counts[SHORT] == counts[LONG] == 100 and not invalid and correct == n)
    return dict(trials=n, short=counts[SHORT], long=counts[LONG], correct=correct,
                invalid_ids=invalid, screening_pass=ok,
                mean_total_J=fmean(energy) if len(energy) == n else None)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--score", help="score a filled copy of trials.csv")
    p.add_argument("--other-w", type=finite, help="average external power excluding coils and RC")
    p.add_argument("--coil-w", type=finite, default=.140, help="power of one active coil")
    p.add_argument("--supply", type=finite, default=3.0, help="DC voltage for simulation")
    p.add_argument("--meter-mohm", type=finite, default=10.0, help="meter in megohms")
    p.add_argument("--cap-uf", type=finite, default=1.0, help="total capacitance in uF")
    opts = p.parse_args()
    if opts.score:
        with open(opts.score, encoding="utf-8-sig", newline="") as stream:
            result = score(stream)
        for k, v in result.items():
            print(k, v)
        return 0 if result["screening_pass"] else 1
    if opts.coil_w < 0 or (opts.other_w is not None and opts.other_w < 0):
        p.error("powers must be nonnegative")
    cell = Cell(supply=opts.supply, meter=opts.meter_mohm*1e6, c=opts.cap_uf*1e-6)
    print("SIMULATION ONLY, no hardware data")
    print(f"tau = {cell.tau:.9f} s, equilibrium thermal noise (300 K) = "
          f"{math.sqrt(1.380649e-23*300/cell.c)*1e9:.5f} nV rms")
    for t in (SHORT, LONG):
        out = cell.run(t)
        coil = opts.coil_w*(cell.charge+cell.reset)
        print(f"wait {t:g} s, complete cycle {out['duration']:.3f} s")
        print(f"  charged {out['start']:.9f} V, sample {out['endpoint']:.9f} V, "
              f"guess {guess(out['endpoint']):g} s, after reset {out['after_reset']:.3g} V")
        print(f"  source {1e6*out['source']:.9f} uJ, stored {1e6*out['stored']:.9f} uJ, "
              f"balance {out['balance']:.3g} J")
        print("  losses (uJ)", " ".join(f"{k}={1e6*v:.9f}" for k, v in out["losses"].items()))
        print(f"  coil estimate {coil:.6f} J")
        if opts.other_w is None:
            print("  system total unknown without external controller/reader input")
        else:
            total = out["source"]+coil+opts.other_w*out["duration"]
            print(f"  illustrative system total {total:.9f} J")
    print("Fixed design envelope (independent of command-line overrides)")
    for k, (a, b) in limits().items():
        print(f"  {k}  {a:.9f} to {b:.9f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
