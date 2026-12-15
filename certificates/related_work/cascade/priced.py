"""State-dependent high payments, two complementary transfer operators.
Design uses NumPy only. Integer and Fraction checks do not depend on it.
"""
from pathlib import Path
import sys, json
from functools import lru_cache
from unittest.mock import patch

here = Path(__file__).resolve().parent
old = here.parent/'clockwork'
sys.path.insert(0,str(old))
import tensor as t
import importlib.util
spec = importlib.util.spec_from_file_location('ledger_clock',old/'ledger.py')
prev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prev)
from tensor import Q,N,v,base,B,Z,w,ref,law,option,read,beta,ceilq,powerclip
assert __debug__ and N==79
z = 8000
theta = ref.T
grid = 10**12


def inv_up(x,h=z):
    return 1/powerclip(x,h)


def power_up(x,h):
    acc = Q(1)
    while h:
        if h&1:
            acc = Q(ceilq(acc*x*base),base)
        x = Q(ceilq(x*x*base),base)
        h //= 2
    return acc


@lru_cache(None)
def masses(i,j):
    lo,hi,b,f = v.band(i,j)
    ell = b/B
    assert b==beta*v.g[j]/v.g[i] and hi==(1/ell-1)/(B-1)
    m = min(Q('.001'),Q('.15')*(1-ell))
    c = (B-1)/(1-lo)
    a = min(m,c*(hi-lo))
    end = 1/power_up(1+a,z-1)
    val = (1-end)/(c*(z-1)) + (hi-lo-a/c)*inv_up(1+m)
    mass = f*(hi-lo)
    return ceilq(mass*base),ceilq(min(mass,f*val)*base),ell*(1+m)


@lru_cache(None)
def data(L):
    u,_ = law(L,True)
    y = [Q(a,grid) for a in json.loads((ref.folder/'states.json').read_text())[str(L)+'-1']]
    m,d,(a0,a1,_,_) = ref.geometry(L,True)
    assert m==Q('.001') and d==(1+m)/Z
    assert u*B>theta**(L+1)*(1+m)
    gamma = powerclip(1+m,z)
    pref = ref.up((1-1/B)*d**(L-1))
    H,D,H0 = [],[],[]
    least = Q(1)
    best = Q(0)
    for i in range(N):
        hi,di,raw = [],[],[]
        for j in range(N):
            mass,cost,e = masses(i,j)
            assert 1<=theta*y[j]<=theta*y[j]/y[i]<=ref.H
            assert e*theta*y[j]<=y[i]
            a = theta*y[j]-1
            b = theta*y[j]-y[i]
            discount = pref*v.g[i]*e/(1-e)*(a0*a+a1*b)
            reserve = ref.down(1-discount)
            assert 0<u<=reserve<=1-discount<=1
            least = min(least,reserve)
            best = max(best,reserve)
            # high output uses unit mass before the edge multiplier.
            attenuation = ceilq(base*inv_up(reserve/u))
            assert 0<attenuation<=base
            raw.append(mass)
            hi.append(attenuation)
            di.append(max(cost,ceilq(mass/gamma)))
        H0.append(raw)
        H.append(hi)
        D.append(di)
        assert sum(di)<=base<=sum(raw)
    assert all(0<d<=h<=gamma*d for u0,u1 in zip(H0,D) for h,d in zip(u0,u1))
    print('front',L,'high fractions',float(least),float(best),'max row D',max(map(sum,D))/base,flush=True)
    return H0,H,D


def design(L,steps=25):
    import numpy as np
    M,H,D = [np.array(u,dtype=float)/base for u in data(L)]
    def high(A):
        # High operator on the contiguous last dimension.
        X = A[:,None,:]*H[None,:,:]
        order = np.argsort(-X,axis=-1)
        m = np.take_along_axis(M[None,:,:],order,axis=-1)
        w = np.minimum(m,np.maximum(0,1-m.cumsum(axis=-1)+m))
        return np.sum(w*np.take_along_axis(X,order,axis=-1),axis=-1)
    def step(A):
        return np.minimum(D@high(A),high(D@A))
    X = np.ones((N,N))
    for _ in range(steps):
        Y = np.maximum(step(X),step(X.T))
        X = Y/Y.max()
    return np.rint(X*grid).astype('int64').tolist()


def high(M,H,x):
    vals = []
    for mass,gain in zip(M,H):
        order = sorted(range(N),key=lambda j:x[j]*gain[j],reverse=True)
        val,left = 0,base
        for j in order:
            amount = min(left,mass[j])
            val += x[j]*gain[j]*amount
            left -= amount
            if not left:
                break
        assert left==0
        vals.append(val)
    return vals


@lru_cache(None)
def certify(L):
    X = json.loads((here/f'bound{L}.json').read_text())
    M,H,D = data(L)
    assert len(X)==N and all(len(row)==N for row in X)
    assert all(type(r)==int and r>0 for row in X for r in row)
    def right(A):
        return [high(M,H,row) for row in A]
    val = Q(0)
    for Y in (X,list(map(list,zip(*X,strict=True)))):
        lr = t.left_times(D,right(Y))
        rl = right(t.left_times(D,Y))
        val = max(val,max(Q(min(lr[i][j],rl[i][j]),base**3*X[i][j])
                          for i in range(N) for j in range(N)))
    C = Q(ceilq(val*grid),grid)
    ratio = Q(max(map(max,X)),min(map(min,X)))
    assert 0<C<Q('.050859965764') and ratio<10
    print('L',L,'cert C',C,'decimal',float(C),'max/min',float(ratio),flush=True)
    return C


def speed(k,mo):
    assert mo
    row,L = option(k,True)
    C = certify(L)
    u,_ = law(L,True)
    par = read(k,L)
    r,rho = Q(par['r']),Q(par['rho'])
    assert beta**7 < r*rho and 0<rho<1
    log = v.budget.log_interval
    extra = (log(1/C)[0]/2-log(r*rho/beta**7)[1])/z
    new = prev.cbook.fl((log(u*B/Z**2)[0]/2+extra)/log(r)[1])
    assert new>row[1] and row==ref.rate(int(r),rho,L,True)
    print('rate',k,L,prev.a.fmt(new))
    return 6,new,row[2]


if __name__=='__main__':
    if '--design' in sys.argv:
        for L in (20,21):
            X = design(L)
            (here/f'bound{L}.json').write_text(json.dumps(X,separators=(',',':'))+'\n')
    for L in (20,21):
        certify(L)
    with patch.object(prev,'enhance',speed):
        for keys in (w.ks[:-1],[15,12]):
            T,crit,V = prev.ledger(keys,True)
            if len(keys)>2:
                assert T<Q('28.70257691')
                prev.width(T)
                print('growth shortfall T=28, omit 24',prev.a.fmt((crit-28)*V[0]+2*Q('1e-7')*(V[1]-V[0]),15))
    print('PASS. Conditional on upstream pricing, reference and implementation bounds.')
