"""Combined M0 ledger. No claim about the unresolved root count."""
from tensor import *
from unittest.mock import patch
cbook=a.bk
logs=v.budget.log_interval
z=8000
cache={}
def enhance(k,mo):
    assert mo
    if k in cache:return cache[k]
    old,L=option(k,True)
    rec=read(k,L)
    assert L in (20,21)
    u,C0=law(L,True)
    r=Q(rec['r']);rho=Q(rec['rho'])
    assert r*rho>beta**7 and C<C0 and 0<rho<1
    extra=(logs(1/C)[0]/2-logs(r*rho/beta**7)[1])/z
    y=(logs(u*B/Z**2)[0]/2+extra)/logs(r)[1]
    new=cbook.fl(y)
    assert new>old[1] and ref.rate(int(r),rho,L,True)==old
    cache[k]=6,new,old[2]
    print('head',k,'old',a.fmt(old[1]),'new',a.fmt(new),'h',a.fmt(old[2]))
    return cache[k]
def ledger(keys,strong):
    nu=Q('1e-7')
    get=enhance if strong else ref.speed
    with patch.object(cbook,'row',get):
        tags,rows=cbook.plan(sorted(keys,reverse=True),True)
    tags+=['S7','S5']
    P=[Q(cbook.pricing(t if type(t)==int else cbook.arity(t))) for t in tags[:-2]]+[Q(6),Q(5)]
    V=[rows[t][1] for t in tags]
    assert all(i>j for i,j in zip(V,V[1:]))
    assert all(rows[t][0]==6 and rows[t][2]>Q('.897') for t in tags[:-2])
    assert P[-3:]==[7,6,5]
    Tlim=4+P[0]+2*nu+(1-sum((p-q)*r for p,q,r in zip(P,P[1:],V[1:])))/V[0]
    T=cbook.ceil(Tlim+Q('1e-18'),8)
    X=G=Q(0)
    for p,t in zip(P,tags,strict=True):
        new=T-4-p-2*nu
        assert new>X and p>=rows[t][0]+1
        if t=='c7':assert X>13
        G+=(new-X)*rows[t][1]
        X=new
    assert G>1 and G==1+(T-Tlim)*V[0]
    mu=11/Q('.897')-4+nu
    assert max(26,16+mu,14+mu,8+mu+max(6,3+(6+mu)/2),4+X+5)<T
    print('M0',len(keys),'enhanced',strong,'critical',a.fmt(Tlim,15),'T',a.fmt(T,8),
          'G-1',a.fmt(G-1,16),'root limit',a.fmt(32-Tlim,14))
    print('    IF epochs=3.28',a.fmt(T-Q('.72'),8))
    return T,Tlim,V
def width(T):
    K=Q('27.69')
    W=Q('1.00903')
    assert K+W<T and W>1+1/(4*K)
    print('width k',float(K),'exponent',float(W),'sum',float(K+W))
if __name__=='__main__':
    C=certificate(z,json.loads((here/'potential.json').read_text()))
    for keys in [w.ks[:-1],[12,15]]:
        T0,_,_=ledger(keys,False)
        T,crit,V=ledger(keys,True)
        assert T<T0
        width(T)
        if len(keys)>2:
            assert T0==Q('28.70271416')
            gap=(crit-28)*V[0]+2*Q('1e-7')*(V[1]-V[0])
            print('growth deficit when T=28, omit 24',a.fmt(gap,15))
            assert gap>Q('.036')
    print('PASS conditional on the previous certificates')
