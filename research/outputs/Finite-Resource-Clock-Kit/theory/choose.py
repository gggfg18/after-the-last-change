"""Screen a model specification. All judgments outside the explicitly certified cases are numerical."""
from frontier import min_states,common_bounds,finite_cost,copy_design,require
from design import optimize
import json,argparse,math
from pathlib import Path
from design import path
def choose(s,l,acc,n,b):
    require(isinstance(n,int) and 1<=n<=10000001 and math.isfinite(b) and b>=0 and .5<acc<1,"invalid specification")
    v=2*acc-1
    need=min_states(s,l,acc)
    ans=dict(short_s=s,long_s=l,target=acc,n_cap=n,B_cap=b,minimum_dimension_no_budget=need,
             interpretation="Numerical screening of ideal parameters, not physical energy or guaranteed tolerance.")
    if n<need:return dict(**ans,verdict="insufficient_states")
    fixed=finite_cost(n,s,l,acc)
    base=common_bounds(s,l,v)
    ans['initial_lower']=max(fixed['necessary_B'],base['lower_B_any_n'])
    nominal=(s,l,acc)==(.1,2.,.91)
    if nominal and b<=1.91186:return dict(**ans,verdict="excluded_by_certified_budget")
    if b<ans['initial_lower']-1e-10:return dict(**ans,verdict="below_numerical_lower_bound")
    if nominal and b>=3.006265:
        return dict(**ans,verdict="certified_nominal_design",rates=[3.055,4.183,6.662,.2516],
                    mu=[.9927,.00723,.00007],decision="C means long. See cert/low_cost.py for strict inequalities.")
    if n>=3 and b>0:
        for e in json.loads(Path(__file__).with_name('devices.json').read_text())['devices']:
            if 'rates' not in e or 'channel' in e:continue
            pi,L=path(e['rates'])
            # Leave a small numerical margin between displayed and requested success.
            try:r=optimize(pi,L,[s,l],[.5,.5],acc+1e-10)
            except ValueError:continue
            if r and r['B']<b-1e-10:
                return dict(**ans,verdict='numerical_candidate',rates=e['rates'],solution=r)
    for k in sorted({need,n}):
        p=finite_cost(k,s,l,acc)
        if p['sufficient_B']<b-1e-10:
            return dict(**ans,verdict='numerical_candidate',states=k,solution=p)
    copies=copy_design(s,l,acc)
    if copies['states']<=n and copies['sufficient_B']<b-1e-10:
        return dict(**ans,verdict='numerical_candidate',solution=copies)
    return dict(**ans,verdict='unresolved',reason='Sufficient constructions and necessary bounds do not meet.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k,v in [('short',.1),('long',2.),('target',.91),('budget',3.1),('states',3)]:
        a.add_argument('--'+k,type=type(v),default=v)
    p=a.parse_args()
    try:print(json.dumps(choose(p.short,p.long,p.target,p.states,p.budget),indent=2,allow_nan=False))
    except (ValueError,ArithmeticError) as e:a.error(str(e))
