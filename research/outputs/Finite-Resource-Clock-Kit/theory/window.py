"""Guaranteed accuracy over two time windows with a known independent binary output flip."""
import argparse,math,json
from frontier import min_states,gap,finite_cost,require

def window(short,long,accuracy,flip=0.):
    a,b=short;c,d=long
    require(all(math.isfinite(t) for t in [a,b,c,d]) and 0<a<=b and 0<c<=d,'time windows')
    require(.5<=accuracy<=1 and 0<=flip<.5,'accuracy/flip')
    if accuracy==.5:return dict(states=1,possible=True)
    if b>=c and d>=a:return dict(possible=False,reason='overlap, a common duration is allowed')
    require(b<c,'short window should be earlier')
    if accuracy>=1-flip:return dict(possible=False,reason='above or at open readout limit')
    A=.5+(accuracy-.5)/(1-2*flip)
    n=min_states(b,c,A)
    return dict(possible=True,states=n,required_accuracy_before_flip=A,least_favorable=[b,c],
                open_ceiling_after_flip=.5+(1-2*flip)*gap(n-1,b,c)/2,
                design=finite_cost(n,b,c,A),assumptions='unknown exogenous times in fixed windows; independent symmetric flip only')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--short',type=float,nargs=2,default=[.09,.11])
    ap.add_argument('--long',type=float,nargs=2,default=[1.99,2.01])
    ap.add_argument('--accuracy',type=float,default=.91)
    ap.add_argument('--flip',type=float,default=.01)
    a=ap.parse_args()
    print(json.dumps(window(a.short,a.long,a.accuracy,a.flip),indent=2))
