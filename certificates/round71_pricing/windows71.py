"""Independent rational charges for two horizons, plus the direct-leaf ledger."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from hybrid import *
from collections import Counter

L,theta,u,scale=mem.params('main')
A=theta**7
assert 1<A<v.beta and A<Q('1.253') and Q('1.253')*77240<96800
assert (v.beta/v.Z)**7<Q('1.253')**38
@lru_cache(None)
def read2(k):
    if k==12:return updated(k)
    rec=json.loads((here/'windows'/f'p{k}.json').read_text())
    assert rec['k']==k and k in ks and rec['tag']=='mix'
    assert type(rec['r'])==int and rec['r']%2 and 7<=rec['r']<=111339
    assert v.rho<=Q(rec['rho'])<1 and list(map(Q,rec['exit']))==a.updated
    return rec
@lru_cache(None)
def tables():
    t9,t12=mem.table(),profile()
    assert all(0<x<y for u1,u2 in zip(t12,t9,strict=True) for x,y in zip(u1,u2,strict=True))
    return {9:t9,12:t12}
@lru_cache(None)
def rates(rate):
    x=rate/v.beta
    tab=tables()
    one=[None]+[v.up(scale*(rate/v.rho)**k) for k in range(1,49)]
    t={};s={};h={}
    for d in tab:
        h[d]=v.U*sum(rate**j for j in range(d+1))
        for k in range(19,50):
            damp=A*(v.beta-1)/(v.beta-A)*A**(-max(0,k-1-d-L))
            if k==49:assert 49>1+d+L and damp<1
            t[d,k]=v.up(rate**k*min(1,damp)/(v.rho**48*(1-v.beta**(d-46)))/(1-rate/A if k==49 else 1))
            s[d,k]=v.up(72*x**(k-d)/(1-x if k==49 else 1))
    hits=Counter()
    z=[]
    for i,g in enumerate(v.g):
        f={d:v.up(1+h[d]/g) for d in tab}
        row=[v.up(one[k]*tab[12][i][k-1]) for k in range(1,19)]
        for k in range(19,50):
            opt=[(v.up(t[d,k]*tab[d][i][47]+s[d,k]*f[d]),d) for d in tab]
            if k<49:opt.append((v.up(one[k]*tab[12][i][k-1]),0))
            val,which=min(opt)
            hits[which]+=1
            row.append(val)
        z.append(row)
    assert sum(hits.values())==31*v.N
    print('offsets 19..49',rate,dict(hits),flush=True)
    return z
def price(r,rate,exit0):
    assert len(exit0)==50 and 0<min(exit0)<=max(exit0)<7
    x=rate/v.beta
    payment,ell=v.costs(r,exit0,v.up,v.log_bounds)
    assert min(payment)>0 and ell>0
    fees=[v.up(m*(payment[0]+r*v.eta*Q('1e-8'))+Q('.002')+
         sum(c*w for c,w in zip(payment[1:],row,strict=True))) for m,row in zip(v.M,rates(rate),strict=True)]
    mass=v.M[0]+72*x/(1-x)*(1+v.U*(sum(rate**j for j in range(L))+rate**L/(1-rate/A)))
    return payment[0],ell,fees,mass
def verify():
    charged={}
    for k in ks:
        assert 0<=increase(k)<Q('.000042')
        if k==12:continue
        rec=read2(k)
        r=rec['r'];rate=Q(rec['rho']);exit0=tuple(map(Q,rec['exit']))
        J,ell,P,mass=price(r,rate,exit0)
        peak=Q(rec['c'][0])+r*v.M[0]*(v.bern(v.L,v.cap[0])-v.L[0])
        entry=peak/2-P[0]-2*mass*ell
        print('net entry',k,a.fmt(entry,8),'P0',a.fmt(P[0],6),'P78',a.fmt(P[-1],6),flush=True)
        assert entry>1,k
        # Net entry was checked above, only gross entry is needed below.
        charged[r,rate,exit0]=J,Q(0),P
    def fees(r,rate,ex):
        if r==read2(12)['r']:return a.rp.fee(r,rate,ex)
        return charged[r,rate,tuple(ex)]
    assert all(read2(k)['r']!=read2(12)['r'] for k in ks[1:])
    with patch.multiple(v,R=profile(),read=read2,bonus=increase,tilted=fees):v.contracts(ks)
@lru_cache(None)
def speed(k,moment):
    assert not moment
    rec=read2(k);r=Q(rec['r']);rate=Q(rec['rho'])
    log=v.budget.log_interval
    V=a.bk.fl(log((u if k!=12 else 1)*v.B/v.Z**2)[0]/2/log(r)[1])
    H=a.bk.fl(log(v.beta**7/rate)[0]/log(r)[1])
    assert 0<V<H<1
    return 6,V,H
def ledger():
    with patch.object(a,'row',speed):
        for kk in [[12,15],[12,15,20],ks]:
            c,t,g=a.plan(kk,False,detail=len(kk)>3)
            print('candidate',kk,'T',a.fmt(t,8),'threshold',a.fmt(c,14),'trial threshold',a.fmt(33-c,14),'G-1',a.fmt(g-1,16))
        assert t==Q('29.40520839') and g-1>Q('1.8168e-10')
        surplus=a.plan(ks,False,target=Q('29.406'))[2]-1
        assert surplus>Q('.00004125511442')
        print('at 29.406 surplus',a.fmt(surplus,14))
        c0=a.plan(ks[:-1],False)[0]
        print('at 29 without k25 deficit',a.fmt((c0-29)*speed(24,False)[1],14))
        for p in [Q('3.59'),Q('3.58')]:
            b,tt,gg=a.plan(ks,False,p=p)
            assert tt==t+p-4 and gg==g
            print('hypothetical root',p,'T',a.fmt(tt,8))
if __name__=='__main__':
    if '--ledger' not in sys.argv:verify()
    ledger()
