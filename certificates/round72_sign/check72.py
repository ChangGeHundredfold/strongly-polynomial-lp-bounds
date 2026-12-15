"""Rational audit of the finite-memory rows. No floating-point search or optimisation."""
from combined import table,verifier as v,Q,bk,patch,folder,json,sys,keys0,show
from functools import lru_cache
if not __debug__:raise RuntimeError('keep assertions enabled')
B,Z,beta,r0=v.B,v.Z,v.beta,v.rho
assert r0==Q('.94') and v.g[0]==1 and v.g[-1]<Z and v.T[0]==1
assert max(v.M[j]/v.T[k]/(beta*v.g[j]/v.g[-1])**(6-k) for j in range(v.N) for k in range(7))<=72
cfg={'main':(21,'.08','1.0223617','.9994721','1.045224','1.053435'),
     'cross':(14,'.1','1.0280298','.9958178','1.056846','1.067391')}
@lru_cache(None)
def params(tag):
    L,p,theta,u,h,scale=cfg[tag]
    p,theta,u,h,scale=map(Q,(p,theta,u,h,scale))
    a,b=p.numerator,p.denominator
    assert 0<a<b and 1<theta and theta**b<=Z**a and h**b>=Z**(2*a)
    assert 0<u<1 and ((1-u)/(p*(1-1/B)))**b*Z**((b-a)*(L-2))>=1
    assert theta**(L+1)<=min(beta/Z,u*B) and u*beta/Z/theta>1
    P=(B-beta/Z)/(B-1)
    assert 0<P<1 and h>=1+(1-u/theta)*P/(1-P)
    t=[v.T[j]/v.T[j+1] for j in range(5)]
    c=[1+(1-t0)*(h-1) for t0 in t]+[h]
    assert min(t)*u*beta/Z/theta>h and c==sorted(c) and c[0]==1
    assert scale>=max(c[k]**(6-k) for k in range(6))
    print('geometry',tag,'L',L,'theta',show(theta),'u',show(u),'low cap',show(h),'profile',show(scale),'theta^7',show(theta**7),flush=True)
    return L,theta,u,scale
@lru_cache(None)
def get(tag,k):
    rec=json.loads((folder/f'{tag}{k}.json').read_text())
    assert rec['k']==k and k in keys0 and rec['tag']==tag
    r=rec['r']
    assert type(r)==int and 7<=r<=111339 and r%2
    return rec
def price(tag,tab,r,rate,exit0):
    L,t,u,scale=params(tag)
    a=t**7
    assert len(exit0)==50 and min(exit0)>0 and max(exit0)<r
    assert 0<rate<a<beta and rate!=1
    x=rate/beta
    payment,ell=v.costs(r,exit0,v.up,v.log_bounds)
    K=18
    one=[v.up(scale*(rate/r0)**k*payment[k]) for k in range(1,K+1)]
    small=v.up(72*x**(K-8)/(1-x)*max(payment))
    pre=v.U*sum(rate**j for j in range(10))
    def damp(k):return a*(beta-1)/(beta-a)*a**(-max(0,k-10-L))
    assert damp(49)<1 and 49>10+L
    big=v.up(sum(payment[k]*rate**k*min(1,damp(k))/(1-rate/a if k==49 else 1)
                 for k in range(K+1,50))/(r0**48*(1-beta**-37)))
    P=[]
    for M,g,row in zip(v.M,v.g,tab,strict=True):
        charge=sum(z*w for z,w in zip(one,row[:K],strict=True))+small*(1+pre/g)+big*row[47]
        P.append(v.up(M*(payment[0]+r*v.eta*Q('1e-8'))+Q('.002')+charge))
    tail=sum(rate**j for j in range(L))+rate**L/(1-rate/a)
    mass=v.M[0]+72*x/(1-x)*(1+v.U*tail)
    return payment[0],ell,P,mass
def verify(tag,keys,tab):
    @lru_cache(None)
    def read(k):return get(tag,k)
    paid={}
    for k in keys:
        rec=read(k)
        r=rec['r'];rate=Q(rec['rho']);exit0=tuple(map(Q,rec['exit']))
        J,ell,P,mass=price(tag,tab,r,rate,exit0)
        peak=Q(rec['c'][0])+r*v.M[0]*(v.bern(v.L,v.cap[0])-v.L[0])
        entry=peak/2-P[0]-2*mass*ell
        assert entry>1,(tag,k,show(entry))
        print('net entry',tag,k,show(entry,8),'nominal mass upper',show(mass,4),'P0',show(P[0],6),'P78',show(P[-1],6),flush=True)
        # Only H3/H4, rounding, and the gross entry are checked by contracts.
        # Its old geometric mass is not used for any bound. See entry above.
        paid[r,rate,exit0]=J,Q(0),P
    def gross(r,rate,x):return paid[r,rate,tuple(x)]
    with patch.multiple(v,read=read,tilted=gross):
        v.contracts(keys)
@lru_cache(None)
def speed(tag,k):
    rec=get(tag,k);r=Q(rec['r']);rate=Q(rec['rho'])
    L,t,u,scale=params(tag)
    log=v.budget.log_interval
    V=bk.fl(log(u*B/Z**2)[0]/2/log(r)[1])
    H=bk.fl(log(beta**7/rate)[0]/log(r)[1])
    assert 0<V<H<1
    return 6,V,H
def ledger(tag,keys):
    def row(k,moment):
        assert not moment
        return speed(tag,k)
    with patch.object(bk,'row',row):
        ks=sorted(keys,reverse=True)
        tags,rows=bk.plan(ks,False)
        T,H=min((bk.solve(ks,False,h)[0],h) for h in {rows[t][2] for t in tags if rows[t][2]<=rows[ks[0]][2]})
        val,_=bk.solve(ks,False,H,True)
        assert val==T
        print('total',tag,show(bk.ceil(T+Q('1e-18'),8),8),flush=True)
        if tag=='main':
            K=Q('28.398536')
            wide=Q('1.00880328')
            assert wide>1+1/(4*K) and 7<K+wide<T
            print('rectangular front K',show(K,6),'w',show(wide,8),'K+w',show(K+wide,8))
            K2=Q('29.310351')
            w2=Q('1.00852941')
            assert 1+1/(4*K2)<w2 and 7<T<K2+w2<Q('30.3188871')
            print('same width exponent K',show(K2,6),'w',show(w2,8),'K+w',show(K2+w2,8))
            print('at T=29.408 surplus',show(bk.solve(ks,False,H,target='29.408')[1]-1,16))
            for trial in [[15,12],[20,15,12]]:
                a,b=bk.plan(trial,False)
                cutoff,h0=min((bk.solve(trial,False,h)[0],h) for h in {b[t][2] for t in a if b[t][2]<=b[trial[0]][2]})
                tar=bk.ceil(cutoff+Q('1e-18'),8)
                val,sur=bk.solve(trial,False,h0,target=tar)
                assert val==cutoff and sur>1
                print('short plan',trial,'T',show(tar,8),'H',show(h0),'surplus',show(sur-1,16))
            sub=[i for i in ks if i<25]
            V0=rows[sub[0]][1]
            subH=min(H,rows[sub[0]][2])
            crit=bk.solve(sub,False,subH)[0]
            print('T=29 growth with k<=24',show(1-(crit-29)*V0,14),'gap',show((crit-29)*V0,14))
            print('root exponent threshold if all else unchanged',show(33-T,14))
            cond,inc=bk.solve(ks,False,H,rootcost=Q('3.59'),target='28.998')
            assert cond==T-Q('.41') and inc>1
            print('hypothetical only: root 3.59 at 28.998 surplus',show(inc-1,16))
            assert T<Q('29.41367863')
if __name__=='__main__':
    data=table()
    for tag,keys in [('cross',[25]),('main',keys0)]:
        if '--ledger' not in sys.argv:verify(tag,keys,data)
        if '--local' not in sys.argv:ledger(tag,keys)
