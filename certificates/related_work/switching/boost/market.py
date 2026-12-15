"""Rational auxiliary pricing, recursion and exact incremental costs."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import sys,json
from unittest.mock import patch
here=Path(__file__).resolve().parent
root=here.parents[2]
src=root/'round70_sign'
sys.path[:0]=[str(here),str(here.parent/'trim'),str(here.parent/'soft_jump/audit2997'),str(root)]
import fee,dual_check,budget
from fee import bern
from round50_sign.frontier.check import log_bounds,up,down,split
from round54_core.floors import costs
if not __debug__:raise RuntimeError('assertions required')
raw=json.loads((here/'raw.json').read_text())
key,header,gs,ms,cs=raw['raw']
q,n,r0,B,d,rho,eta,U,_,_,chi=map(Q,header.split())
r0=int(r0)
N=int(n)
Z=1+(B-1)*d
beta=B/Z
x=rho/beta
F=[list(map(Q,t.split())) for t in (src/'shrink.cap').read_text().splitlines()]
g=list(map(Q,gs.split()))
M,c0,T,cap,S,L,P0=[list(map(Q,raw[k])) for k in ('M','c','T','cap','step','loss_coeff','P')]
R=[[Q(z,10**18) for z in raw['units'][49*i:49*(i+1)]] for i in range(N)]
base=root/'round56_sign/ledger/up12'
init=list(map(Q,base.with_suffix('.cfg').read_text().split()[:2]+base.with_suffix('.deep').read_text().split()))
conf=json.loads((src/'p0.json').read_text())
w=[Q(z,conf['scale']) for z in conf['b']]
old=w[7];w=w[:6]
W=[sum(w[:j]) for j in range(1,7)]
assert N==27 and q==6 and key=='p0' and raw['parts']==24 and Q(raw['const'])==0
assert raw['r']==r0 and Q(raw['x'])==x and len(F)==N and all(len(f)==N for f in F)
assert len(init)==50 and len(raw['units'])==N*49 and min(min(t) for t in R)>=0
assert len(g)==len(M)==len(c0)==len(cap)==N and g[0]==1 and g[-1]<=Z
assert all(a<b for a,b in zip(g,g[1:])) and min(M)>0 and 0<rho<1 and 0<d<1<B
assert len(L)==len(S)==len(T)==7 and sorted(T)==T and sorted(L)==L
assert M==list(map(Q,ms.split())) and c0==list(map(Q,cs.split()))
assert cap==[(B-beta*y/g[-1])/(B-1) for y in g] and min(T)==1 and T[-1]==chi<16
assert sum(map(abs,w))+old<6 and 0<old<min(W) and sum(w)==1 and eta*chi*6<1
assert (src/'shrink.txt').read_text().splitlines()==raw['raw']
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
    assert 13<=k<=25
    with patch.multiple(fee,src=src,here=here):
        return fee.price('shrink_'+str(k),(T,cap),show)
def cut_cost(r,table):
    assert 1<r<=r0 and r%2 and len(table)==50 and 0<min(table)<=max(table)<r
    burden,ell=costs(r,table,up,log_bounds)
    toll=[up(mi*(burden[0]+r*eta*Q('1e-8'))+sum(t*z for t,z in zip(row,burden[1:],strict=True))+Q('.002')) for mi,row in zip(M,R)]
    return burden[0],ell,toll
@lru_cache(None)
def entry_mass():
    t=max(M[j]/T[k]/band(i,j)[2]**(6-k) for i in range(N) for j in range(N) for k in range(7))
    return M[0]+x*t/(1-x)*(1+U/(1-rho))
def certify(k,r,alpha,c,table,parts=24):
    step=[z+bonus(k,True) for z in S]
    J,Lmax,P=cut_cost(r,table)
    chord=down(log_bounds(1+eta*chi*max(W))[0]/(chi*max(W)))
    def success(u):return chord*min(split([Q(0)]+[z-old for z in W],u)[1])
    peak=c[0]+r*M[0]*(bern(L,cap[0])-L[0])
    entry=peak/2-P[0]-2*entry_mass()*Lmax
    assert 0<alpha<Q(1,2) and len(c)==N and min(c)>0 and entry>1 and parts>0
    kw=dict(r=r,alpha=alpha,M=M,P=P,c=c,T=T,J0=J,x=x,cap=cap,step=step,loss_coeff=L,
            parts=parts,const=Q(0),success=success,band=band)
    result=[dual_check.from_state(i,kw) for i in range(N)]
    vl,vu,h,hu=budget.rate((q,Q(r),B,d,rho))
    print('k',k,'r',r,'cells',N*N*parts,'gap>',min(z[0] for z in result)*10**7//1-1,'/10^7',
          'entry>',int(entry),'depth',max(z[1] for z in result),'v,h floor /10^12',vl*10**12//1,h*10**12//1,flush=True)
    return P
if __name__=='__main__':
    j,ell,p=cut_cost(r0,init)
    assert j==Q(raw['J0']) and all(0<=t-u<Q('1e-10') for t,u in zip(p,P0))
    print('checked 1323 masses against combined bills, inflation < 1e-10')
    for k in range(13,26):bonus(k,True)
