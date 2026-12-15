"""Deterministic, word-dependent transfer bounds on the 79-state front."""
from probe import *
from functools import lru_cache
import json
N=v.N
assert __debug__ and N==79
base=10**14
def ceilq(x):
    return -(-x.numerator//x.denominator)
def powerclip(x,z):
    # Lower decimal-grid bound for x^z, saturated once its reciprocal is tiny
    w=Q(1)
    while z:
        if z&1:w=min(Q(base),Q(int(w*x*base),base))
        x=min(Q(base),Q(int(x*x*base),base))
        z//=2
    return w
@lru_cache(None)
def table(z):
    M=[];D=[]
    for i in range(N):
        m=[];d=[]
        for j in range(N):
            l,h,b,f=v.band(i,j)
            a=min(Q('.001'),Q('.15')*(1-b/B))
            c=(B-1)/(1-l)
            t=min(a,c*(h-l))
            # Split at c(h-w)=a, then drop the negative endpoint term.
            L=1/(c*(z-1))+(h-l-t/c)/powerclip(1+a,z)
            mass=f*(h-l)
            m.append(ceilq(mass*base))
            d.append(ceilq(min(mass,f*L)*base))
        M.append(m);D.append(d)
    assert all(sum(m)>=base for m in M)
    return M,D
def apply(H,x):
    order=sorted(range(N),key=x.__getitem__,reverse=True)
    y=[]
    for row in H:
        r=base;acc=0
        for j in order:
            t=min(r,row[j])
            acc+=t*x[j]
            r-=t
            if not r:break
        y.append((acc+base-1)//base)
    return y
def blocks(z,K):
    M,D=table(z)
    cur={'':[base]*N}
    for _ in range(K):
        cur={b+w:apply(H,x) for w,x in cur.items() for b,H in [('1',M),('0',D)]}
    # ensure monotone voting by taking the minimal required majorant
    ratio=powerclip(Q(1001,1000),z)
    paths={w:Q(max(x),base) for w,x in cur.items()}
    def flip(w):
        return ''.join('0' if i=='1' else '1' for i in w)
    for w in sorted(cur,key=lambda s:-s.count('1')):
        for k,bit in enumerate(w):
            if bit=='0':
                x=w[:k]+'1'+w[k+1:]
                paths[w]=max(paths[w],paths[x]/ratio)
    result,worst=max((x*paths[flip(w)],w) for w,x in paths.items())
    print('order',z,'length',K,'root',float(result)**(1/K),'witness',worst,
          'one',max(map(sum,D))/base,flush=True)
    return result,paths
if __name__=="__main__":
    for t in [4,6,8]:
        blocks(8000,t)
