"""Import only the independent 79-state geometry. Keep all certificate inputs separate."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import market as m
from market import Q,src,json,here,root,eta,chi,T,L,S,q,old,fee,patch,up,down,budget
from functools import lru_cache
row=(src/'tuned.row').read_text().splitlines()
assert row[:5]==(src/'tuned.txt').read_text().splitlines()
prev=root/'round69_pricing'
assert row[5:]==(prev/'nova.row').read_text().splitlines()[5:]
prior=(prev/'nova.txt').read_text().splitlines()
assert row[0]==prior[0]=='p0' and row[2:4]==prior[2:4]
assert all(a==b or j in (2,8) for j,(a,b) in enumerate(zip(row[1].split(),prior[1].split(),strict=True)))
q1,n,rr,B,d,rho,et,U,al0,_,chi1=map(Q,row[1].split())
assert q==q1==6 and n==79 and rr==111231 and et==eta and chi1==chi and rho==m.rho
assert (src/'tuned.cfg').read_text().split()[-1]=='.15,.995'
assert (src/'tuned.deep').read_text().split()==(prev/'nova.deep').read_text().split()
assert [list(map(Q,t)) for t in json.loads((src/'p0.cache').read_text())]==[S,L]
assert T==[Q(1)]*3+[1+Q('.995')*(chi-1)*Q('.15')**(6-j) for j in range(3,6)]+[chi]
for name in ('p0.json','p0A.sq','p0B.sq','p0.knots'):
    assert (src/name).read_bytes()==(prev/name).read_bytes()
N=int(n);r0=int(rr)
Z=1+(B-1)*d
beta=B/Z
x=rho/beta
g,M,c0=[list(map(Q,t.split())) for t in row[2:5]]
F=[list(map(Q,t.split())) for t in row[5:]]
cap=[(B-beta*y/g[-1])/(B-1) for y in g]
assert len(g)==len(M)==len(c0)==len(F)==N and g[0]==1 and g[-1]<=Z and min(M)>0
assert all(a<b for a,b in zip(g,g[1:])) and all(len(t)==N for t in F)
tab=json.loads((src/'group.cache').read_text())
assert len(tab)==49 and all(len(t)==40 and min(t)>=0 for t in tab)
R=[[Q(t[i//2],10**18) for t in tab] for i in range(N)]
init=list(map(Q,(src/'tuned.cfg').read_text().split()[:2]+(src/'tuned.deep').read_text().split()))
assert len(init)==50
raw={'alpha':str(al0)}
@lru_cache(None)
def bonus(k,show=False):
    if k==12:return Q(0)
    assert 13<=k<=25
    with patch.multiple(fee,src=src,here=here):
        return fee.price('shrink_'+str(k),(T,cap),show)
def read(k):
    if k==12:return r0,al0,c0,init
    t=json.loads((here/f'f{k}.row').read_text())
    assert type(t['r']) is int
    return t['r'],Q(t['alpha']),list(map(Q,t['c'])),list(map(Q,t['table']))
@lru_cache(None)
def band(i,j):
    h=(Z*g[i]/g[j]-1)/(B-1)
    l=(Z*g[i]/g[j+1]-1)/(B-1) if j+1<N else Q(0)
    b=beta*g[j]/g[i]
    assert 0<=l<h<=Q('.19') and b>1 and b*h<=cap[j] and 0<F[i][j]<=1
    return l,h,b,F[i][j]*U/g[i]
