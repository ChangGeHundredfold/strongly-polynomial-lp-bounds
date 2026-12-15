"""Replay after recalibrating the odd branching factors at each transfer rate."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
S0=here.parents[1]/'round70_pricing'
dest=here/'joined'
sys.path.insert(0,str(S0))
import account as a
import verify as altv
from unittest.mock import patch
assert Path(altv.__file__).resolve()==S0/'verify.py'
bk=a.bk
Q=a.Q
def read(k):
    rec=json.loads((dest/f'k{k}.json').read_text())
    old=a.read(k)
    assert rec['k']==k and rec['rho']==old['rho'] and rec['al']==old['al'] and rec['r']<=old['r']
    assert set(rec)=={'k','r','al','c','rho'} and k in altv.keys0
    return rec
def create(keys):
    import tilt
    dest.mkdir(exist_ok=True)
    for k in keys:
        rec=a.read(k)
        rate=float(rec['rho']);al=float(rec['al'])
        p=tilt.make(k)
        hi=rec['r']
        low=hi-190
        def check(r):
            return tilt.check(p,r,al,rate,slack=.04)
        while hi-low>2:
            mid=low+2*((hi-low)//4)
            if check(mid) is not None:hi=mid
            else:low=mid
        r=min(hi+2,rec['r'])
        c=check(r)
        if c is not None and r<rec['r']:
            print('calibrated',k,rec['r'],r,flush=True)
            rec['r']=r
            rec['c']=[f'{t:.8f}' for t in c]
        (dest/f'k{k}.json').write_text(json.dumps(rec)+'\n')
def show():
    ks=sorted(altv.keys0,reverse=True)
    # a.read is left untouched for checking the original ceilings.
    @a.lru_cache(None)
    def prices(k,mo):
        rec=read(k)
        r=Q(rec['r']);rho=Q(rec['rho'])
        q0,r0,b,d,t,L=bk.cb.data['tuned']
        assert (q0,b,d,t)==(6,altv.B,altv.d,altv.rho) and 0<L<2049
        v,_,h,_=a.budget.rate((6,r,b,d,rho))
        if mo:
            lg=a.budget.log_interval
            A=r*rho/altv.beta**7
            assert A>1
            v=(lg(b/altv.Z**2)[0]/2+(lg(7999/L)[0]/2-lg(A)[1])/8000)/lg(r)[1]
        return 6,bk.fl(v),bk.fl(h)
    with patch.object(bk,'row',prices):
        for mo in (False,True):
            opts=[]
            for top in ks:
                kk=[t for t in ks if t<=top]
                val,H=a.tryplan(kk,mo,False)
                opts.append((val,H,kk))
            val,H,kk=min(opts)
            crit,G=bk.solve(kk,mo,H,True)
            assert crit==val
            print('root threshold',a.show(33-val,14))
            print('hypothetical root 3.57',a.show(bk.solve(kk,mo,H,rootcost=Q('3.57'))[0],14))
            for short in [[12],[15,12],[17,15,12],[18,15,14,12],[19,18,15,14,13,12]]:
                print('reduced',short,'threshold',a.show(a.tryplan(short,mo)[0],14))
if __name__=='__main__':
    if '--make' in sys.argv:create(altv.keys0)
    else:
        if '--check' in sys.argv:
            with patch.object(altv,'read',read):
                altv.contracts(altv.keys0)
        show()
