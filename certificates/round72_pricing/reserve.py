"""Renewal bounds on virtual slot masses; all certification is rational."""
from pathlib import Path
import sys,json
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'round71_pricing'))
import windows71 as w
from windows71 import v,Q,a,patch,lru_cache
from math import comb
B,Z,beta=v.B,v.Z,v.beta
T=w.theta
H=Q('1.045224')
assert T**2<=H
def up(x,n=10**16):return Q(-(-x*n//1),n)
def down(x,n=10**12):return Q(x*n//1,n)
def geometry(L,mo):
    m=Q('.001') if mo else Q(0)
    d=(1+m)/Z
    z=T*d
    assert 0<z<1 and 2<=L<=26
    U=[up(z**j) for j in range(L)]
    def coeff(u):
        return 1-u[1],T*u[1]+sum((T**j-T**(j-1))*u[j] for j in range(2,L))
    a0,a1=coeff(U)
    for _ in range(5):
        U=[min(U[j],up(d**j*(1+sum((T**p-T**(p-1))*U[L-1+p-j] for p in range(1,j+1))))) for j in range(L)]
        assert U[0]==1 and all(0<y<x for x,y in zip(U,U[1:]))
    return m,d,(*coeff(U),a0,a1)
def design(L,mo):
    # Optional solver proposes y_i=1/G_i only. Not used by the checker.
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    n=v.N
    g=np.array(v.g,float)
    m,d,(a0,a1,_,_)=geometry(L,mo)
    ell=g[None,:]/(g[:,None]*float(Z))
    e=ell*(1+np.minimum(float(m),.15*(1-ell)))
    f=(1-1/float(B))*float(d)**(L-1)*g[:,None]*e/(1-e)*1e6
    i,j=np.indices(f.shape)
    z=np.arange(n*n)
    def mat(A,B,C):
        return coo_matrix((np.r_[A.ravel(),B.ravel(),C.ravel()],(np.tile(z,3),np.r_[i.ravel(),j.ravel(),np.full(n*n,n)])),shape=(n*n,n+1)).tocsr()
    from scipy.sparse import vstack
    F=vstack([mat(-f*float(a1),f*float(T*(a0+a1)),-np.ones_like(f)),mat(-np.ones_like(f),e*float(T),np.zeros_like(f))])
    rr=linprog(np.r_[np.zeros(n),1],A_ub=F,b_ub=np.r_[(f*float(a0)).ravel(),np.full(n*n,-1e-7)],
               bounds=[(max(1/x,1/float(T)+1e-10),1) for x in g]+[(0,None)],method='highs')
    assert rr.success
    return [min(10**12,round(x*10**12)) for x in rr.x[:-1]]
@lru_cache(None)
def law(L,mo):
    y=[Q(x,10**12) for x in json.loads((folder/'states.json').read_text())[f'{L}-{int(mo)}']]
    assert y[0]==1 and len(y)==v.N and all(max(1/T,1/g)<=h<=1 for h,g in zip(y,v.g))
    m,d,(a0,a1,r0,r1)=geometry(L,mo)
    pref=up((1-1/B)*d**(L-1))
    worst=previous=C=Q(0)
    z=8000
    for i,s in enumerate(v.g):
        err=Q(0)
        for j,t in enumerate(v.g):
            ell=t/(s*Z)
            R=T*y[j]/y[i]
            cap=min(m,Q('.15')*(1-ell))
            e=ell*(1+cap)
            assert 0<ell<=e and 1<=T*y[j]<=R<=H and e*R<=1 and e<1
            c=pref*s*e/(1-e)
            a=T*y[j]-1;b=T*y[j]-y[i]
            assert 0<=a<=b
            worst=max(worst,c*(a0*a+a1*b))
            previous=max(previous,c*(r0*a+r1*b))
            if mo:
                l,h,k,f=v.band(i,j)
                assert k/B==ell and h==(1/ell-1)/(B-1)
                # Positive partial binomial expansion of (1+cap)^8000.
                den=sum(Q(comb(z,n))*down(cap)**n for n in range(21))
                err+=up(f*((1-l)/((B-1)*(z-1))+(h-l)/den))
        C=max(C,err)
    u=down(1-worst)
    assert 0<worst<=previous and 1-u>=worst
    P=(B-beta/Z)/(B-1)
    assert H>=1+(1-u/T)*P/(1-P)
    assert T**(L+1)<=min(beta/Z,u*B/(1+m)) and u*beta/Z/T>1
    ratios=[v.T[i]/v.T[i+1] for i in range(5)]
    assert min(ratios)*u*beta/Z/T>=H
    if mo:
        C=up(C,10**10)
        assert 0<C<1 and C*(1+m)**z>=1
    else:C=Q(1)
    print('reserve',L,mo,'u',float(u),'unrefined',float(1-previous),'C',float(C),flush=True)
    return u,C
if __name__=='__main__':
    if '--design' in sys.argv:
        data={f'{L}-{int(mo)}':design(L,mo) for L in (20,21,23) for mo in (False,True)}
        (folder/'states.json').write_text(json.dumps(data)+'\n')
    for L in (20,21,23):
        for mo in (False,True):law(L,mo)
