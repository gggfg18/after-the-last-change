"""Exploratory nested tests of size from a score under the CTMC assumptions."""
from pathlib import Path
from fractions import Fraction
from decimal import Decimal as D, localcontext,ROUND_CEILING
import argparse,json,sys
from limits import bracket
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'experiment'))
from evaluate import evaluate
from binomial import upper_tail

def infer(report,limit=128):
    w=report['windows_s']
    # Give the null the largest time ratio, even if actual times are less favorable.
    ratio=Fraction(w['long'][1])/Fraction(w['short'][0])
    if not 1<=limit<=2048:raise ValueError('choose cap 1..2048')
    curve=[]
    for states in range(1,limit+1):
        v=bracket(states-1,ratio)[1]
        with localcontext() as c:
            c.prec=45;c.rounding=ROUND_CEILING
            p=min(D(1),(1+v)/2)
        _,tail=upper_tail(report['n'],report['correct'],p)
        curve.append(dict(states=states,model_success_cap=str(p),tail_upper=str(tail)))
        if tail>D('.025'):break
    return dict(min_states_supported=curve[-1]['states']+int(tail<=D('.025')),curve=curve,
                source=report['source'],note='Exploratory, fixed sample, fixed rule, model-dependent 97.5% one-sided bound. Sequentially test n from 1, stop at first non-rejection. Not a new pre-registered endpoint.')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--plan',required=True)
    ap.add_argument('--csv',required=True)
    ap.add_argument('--plan-sha256',required=True)
    ap.add_argument('--limit',type=int,default=128)
    a=ap.parse_args()
    print(json.dumps(infer(evaluate(a.plan,a.csv,a.plan_sha256),a.limit),indent=2))
