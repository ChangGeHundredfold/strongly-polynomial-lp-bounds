"""Whole-tree exact accounts for the new transfers. Pass --check for cell verification."""
from verify import *
import tightbook as bk
from unittest.mock import patch
if not __debug__:raise RuntimeError('enable assertions')
def show(x,n=12):return bk.show(x,n)
@lru_cache(None)
def tilted_row(k,moment):
    inp=read(k)
    r=Q(inp['r']);rate=Q(inp['rho'])
    assert 1<r<=114000 and r%2==1 and rho<=rate<1
    q0,rbase,b,e,t,ell=bk.cb.data['tuned']
    assert (q0,b,e,t)==(6,B,d,rho) and 0<ell<2049
    v,_,h,_=budget.rate((6,r,B,d,rate))
    if moment:
        Lg=budget.log_interval
        mass=r*rate/beta**7
        assert 1<mass
        # The operator bounding L depends on F,B,d,g only.
        v=(Lg(B/Z**2)[0]/2+(Lg(7999/ell)[0]/2-Lg(mass)[1])/8000)/Lg(r)[1]
    return 6,bk.fl(v),bk.fl(h)
def tryplan(keys,mo,disp=False):
    tags,rows=bk.plan(keys,mo)
    h=rows[tags[0]][2]
    val,H=min((bk.solve(keys,mo,v)[0],v) for v in {rows[t][2] for t in tags if rows[t][2]<=h})
    if disp:
        print('max k',keys[0],'H',show(H),'T',show(val,14),'peak rate',show(rows[tags[0]][1]))
    return val,H
def test(mo):
    ks=list(reversed(keys0))
    candidates=[]
    for top in reversed(ks):
        keys=[k for k in ks if k<=top]
        val,H=tryplan(keys,mo,True)
        candidates.append((val,H,keys))
    val,H,keys=min(candidates)
    crit,G=bk.solve(keys,mo,H,True)
    assert crit==val
    print('threshold for trial exponent',show(33-val,14))
    # A width-only numerical diagnostic at T=29, not a proof of a smaller exponent.
    cand=[k for k in keys if k<=24]
    crit2,H2=tryplan(cand,mo)
    L=1-(crit2-29)*tilted_row(cand[0],mo)[1]
    print('growth under truncation T=29',show(L,14),'shortfall below',show(1-L+Q('1e-14'),14))
    for target in ('29.43','29.425','29.42','29.418','29.415','29.41'):
        if Q(target)>val:
            print('at',target,'extra growth',show(bk.solve(keys,mo,H,target=target)[1]-1,14))
    return val
if __name__=='__main__':
    if '--check' in sys.argv:contracts(keys0)
    with patch.object(bk,'row',tilted_row):
        for mode in [False,True]:
            print('mode',mode)
            test(mode)
