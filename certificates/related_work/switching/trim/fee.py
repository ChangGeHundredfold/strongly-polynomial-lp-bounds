"""Exact Bernstein and prefix tests, and uniform lower bound on the log dividend."""
from pathlib import Path
from fractions import Fraction as Q
import sys,json
from math import comb
here=Path(__file__).resolve().parent
src=here.parents[2]/"round68_pricing"
if not __debug__:raise RuntimeError('enable assertions')

def bern(a,t):
    d=len(a)-1
    return sum(v*comb(d,i)*t**i*(1-t)**(d-i) for i,v in enumerate(a))
def lift(a,k):
    while len(a)<k:
        d=len(a)
        a=[a[0]]+[(j*a[j-1]+(d-j)*a[j])/d for j in range(1,d)]+[a[-1]]
    return a

def restrict(a,j,n):
    # Control i on [j/n,(j+1)/n] from d-i copies of the left and i of the right.
    # Extract common denominator once instead of repeatedly subdividing.
    from math import lcm
    den=lcm(*(v.denominator for v in a))
    z=[int(v*den) for v in a]
    d=len(z)-1
    def weights(h,t):
        return [comb(h,i)*t**i*(n-t)**(h-i) for i in range(h+1)]
    for i in range(d+1):
        x,y=weights(d-i,j),weights(i,j+1)
        yield Q(sum(v*w*z[t+s] for t,v in enumerate(x) for s,w in enumerate(y)),den*n**d)

def price(tag,cap,show=False):
    obj=json.loads((here/(tag+'.json')).read_text())
    name=obj['origin']
    k=obj['k']
    assert tag==name+'_'+str(k) and k>=7 and len(obj["u"])==k
    assert type(obj["scale"]) is int and obj["scale"]>0 and all(type(t) is int for t in obj["u"])
    key,head,*rest=(src/(name+'.txt')).read_text().splitlines()
    eta=Q(head.split()[6])
    old=json.loads((src/(key+'.json')).read_text())
    raw=[Q(v,old['scale']) for v in old['b']]
    w=raw[:6]
    phi=raw[7]+2*raw[6]
    assert sum(w)==1 and 0<phi<min(sum(w[:j]) for j in range(1,7))
    u=[Q(t,obj['scale']) for t in obj["u"]]
    assert min(sum(u[:j]) for j in range(1,k+1))>0
    U=sum(map(abs,u))
    slopes=[k*(k-1)*(a-b) for a,b in zip(u,u[1:])]
    lower=min(k*u[-1],min(min(restrict(slopes,i,80)) for i in range(80)))
    assert lower>Q(1,10**7)
    # Explicit controls for a uniform implementation of the higher arity markets.
    coeff=[]
    for a in range(k):
        coeff.append(u[-a-1]-sum(comb(a,j)*coeff[j] for j in range(a)))
    assert all(u[t]==sum(comb(k-t-1,j)*coeff[j] for j in range(k-t)) for t in range(k))
    C=1+sum(comb(k,j+1)*abs(z) for j,z in enumerate(coeff))
    assert U<32 and C<2**52 and k<=25
    e=[z-k*y for z,y in zip(lift([6*t for t in w],k),u,strict=True)]
    n=obj["n"]
    assert type(n) is int and n>=1
    cost=peak=Q(0)
    for i in range(n):
        a,b=Q(n-i,n),Q(n-i-1,n)
        for j,y in enumerate(restrict(e,i,n),1):
            cost+=abs(y)/(n*k)
            den=1-((k-j)*a**6+j*b**6)/k
            peak=max(peak,cost/den)
    phi1=Q(1+peak*10**10//1,10**10)
    assert 0<peak<phi1<phi
    guard=bern(cap[0],max(cap[1]))
    assert list(cap[0])==sorted(cap[0]) and 1<=guard<=max(cap[0])
    norm=sum(map(abs,w))+phi
    assert eta*max(cap[0])*norm<1
    bonus=eta*(phi-phi1)/(1+eta*norm*guard)
    bonus=Q(bonus*10**14//1,10**14)
    if show:print(tag,'new fee',float(phi1),'U',float(U),'C',round(float(C),2),'gain',float(bonus),flush=True)
    return bonus
