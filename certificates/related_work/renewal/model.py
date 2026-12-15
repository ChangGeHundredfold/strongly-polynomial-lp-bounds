from pathlib import Path
from fractions import Fraction as Q
import sys,json
from functools import lru_cache
from unittest.mock import patch
here=Path(__file__).resolve().parent
root=here.parents[1]
src=root/'round69_pricing'
alt=root/'related_work/switching/boost'
sys.path[:0]=[str(alt),str(here.parent/'dualprofile')]
import market as z
from market import fee,bern,budget,log_bounds,up,down,split,costs,dual_check
if not __debug__:raise RuntimeError('enable assertions')
data={k:list(map(Q,L)) for k,L in json.loads((here/'kernel.json').read_text()).items()}
key,header,gs,ms,cs=(src/'nova.txt').read_text().splitlines()
q,n,r0,B,d,rho,eta,U,al,_,chi=map(Q,header.split())
N=int(n);r0=int(r0)
Z=1+(B-1)*d
beta=B/Z
x=rho/beta
g,M,c0,T,init,S,L=[data[k] for k in ('gg','M','bud','T','a','step','loss')]
cap=[(B-beta*y/g[-1])/(B-1) for y in g]
R=[data['tab'][i::N] for i in range(N)]
F=[list(map(Q,t.split())) for t in (src/'nova.row').read_text().splitlines()[5:]]
assert q==6 and N==79 and key=='p0' and eta==z.eta and chi==z.chi and T[-1]==chi
assert g==list(map(Q,gs.split())) and M==list(map(Q,ms.split())) and c0==list(map(Q,cs.split()))
assert json.loads((src/'p0.json').read_text())['b']==z.conf['b'] and json.loads((src/'p0.json').read_text())['scale']==z.conf['scale']
assert len(R)==N and all(len(t)==49 and min(t)>=0 for t in R)
assert all(len(t)==N for t in (g,M,c0,F,*F)) and 0<min(cap)<=max(cap)<1
def band(i,j):
    h=(Z*g[i]/g[j]-1)/(B-1)
    lo=(Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
    b=beta*g[j]/g[i]
    f=F[i][j]*U/g[i]
    assert 0<=lo<h<=Q('0.19') and b>1 and b*h<=cap[j] and 0<F[i][j]<=1
    return lo,h,b,f
@lru_cache(None)
def bonus(k,show=False):
    if k==12:return Q(0)
    with patch.multiple(fee,src=z.src,here=alt):
        return fee.price('shrink_'+str(k),(T,cap),show)
@lru_cache(None)
def grouped():
    from fine import R as fineR, g as fg, M as fm, T as ft, B as fb, d as fd, F as fF, L as fL, S as fS
    assert (fg,fm,ft,fb,fd,fF,fL,fS)==(g,M,T,B,d,F,L,S)
    return fineR
def charges(r,table,tight=False):
    assert 1<r<=114000 and r%2 and len(table)==50 and 0<min(table)<=max(table)<r
    if tight:assert r<=111339
    burden,ell=costs(r,table,up,log_bounds)
    toll=[up(mi*(burden[0]+r*eta*Q('1e-8'))+sum(t*v for t,v in zip(row,burden[1:],strict=True))+Q('.002')) for mi,row in zip(M,grouped() if tight else R)]
    return burden[0],ell,toll
if __name__=='__main__':
    j,ell,p=charges(r0,init)
    print(max(float(a-b) for a,b in zip(p,data['P'])))
    print('M[0]',float(M[0]),'R/M',list(map(lambda a:round(float(a/M[0]),6),R[0][:15])))
    print('init',list(map(float,init[:10])))
    for k in [12,14,15,18,22]:bonus(k,True)
