"""Audit balanced assignment against the disk implementation and exhaustive optima."""
import sys
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random
from time import perf_counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
sys.path.insert(1,str(here.parent/'related_work/switching/assignment'))
import auction,market

def graph(rng):
    count=0
    for n in range(2,34):
        V=list(range(n))
        for i in range(37):
            s=rng.randrange(n)
            t=s if i==0 else rng.randrange(n)
            edges=[(u,v,rng.randrange(7), (u,v)) for u in V for v in V
                   if u!=v and (v==(u+1)%n or rng.random() < (i%8)/10)]
            d,path=auction.shortest(V,edges,s,t)
            a=[10**5]*n
            a[s]=0
            costs={}
            for _ in range(n-1):
                for u,v,c,_ in edges:
                    a[v]=min(a[v],a[u]+c)
                    costs[u,v]=c
            assert [d[v] for v in V]==[min(x,a[t]) for x in a]
            assert sum(costs[e] for e in path)==a[t]
            assert [s]+[v for u,v in path]==[u for u,v in path]+[t]
            count+=1
    print("capped distances and actual paths vs Bellman-Ford",count)

def sample(rng,n,k,g,scale=1):
    return [[(0,0)]+[(rng.choice((-1,1))*rng.randint(1,n),
                         scale*rng.randint(-3,10)) for _ in range(k)] for _ in range(g)]

def audit(rng):
    stats=Counter()
    for n in (1,2,3,5,9,11):
        for t in range(52):
            m=3 if t<8 else rng.randint(4,25)
            k=rng.choice((5,6))
            a=sample(rng,n,k,m,2**163 if t%9==0 else (Q(1,41) if t%10==0 else 1))
            y,z,c=auction.solve(a,n,True)
            stats.update(c)
            assert z==market.solve(a,n)[1]
            stats['markets']+=1
            if n<=3 and m<=3:
                assert z==market.brute(a,n)
                stats['brute']+=1
            vectors=product((-1,0,1),repeat=n) if n<4 else (
                    tuple(rng.randint(-1,1) for _ in range(n)) for _ in range(6))
            for p in vectors:
                w={a:(p[a-1] if a>0 else -p[-a-1] if a<0 else 0) for a in y}
                for b in (Q(1,100),Q(1,2)):
                    assert sum(max((x-y[u]-b*w[u],w[u]) for u,x in g)[1] for g in a)<=0
                    stats['checks']+=1
    assert stats['twice']>0
    print(dict(stats))

def demo(rng):
    print("dimension copies value changes records at assignment nodes, graph nodes")
    for n,m in ((8,192),(12,384),(22,768)):
        a=sample(rng,n,6,m)
        y,z,c=auction.solve(a,n)
        print(n,m,z,c['switches'],c['market_records'],c['path_records'],flush=True)
if __name__=='__main__':
    rng=Random(650144)
    graph(rng)
    audit(rng)
    demo(rng)
