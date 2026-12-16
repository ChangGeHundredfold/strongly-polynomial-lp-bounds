"""Independent finite oracle for small robust-alignment certificates."""
from align import *
from random import Random
from itertools import combinations
from collections import Counter

def feasible(obs,box,r):
    # Closure of difference bounds; feasibility iff there is no negative cycle.
    d=len(box)
    a=[[box[i]+box[j] if i!=j else Q(0) for j in range(d)] for i in range(d)]
    for i,j,z,w in obs:
        a[i][j]=min(a[i][j],z+r)
        a[j][i]=min(a[j][i],-z+r)
    for k in range(d):
        for i in range(d):
            for j in range(d):a[i][j]=min(a[i][j],a[i][k]+a[k][j])
    return all(a[i][i]>=0 for i in range(d))

def opt(obs,box,r):
    # Enumerate discarded subsets. This oracle is not used by the algorithm.
    ans=sum(e[-1] for e in obs)
    for mask in range(1<<len(obs)):
        cost=sum(e[3] for k,e in enumerate(obs) if mask>>k&1)
        if cost>=ans:continue
        if feasible([e for k,e in enumerate(obs) if not (mask>>k&1)],box,r):ans=cost
    return ans

def verify(obs,box,tau,xi,l,res,run_opt):
    d=len(box)
    z,H,delta=params(l,xi)
    if res.ok:
        p=res.point
        assert p[0]==0 and len(p)==d and all(abs(v)<=r for v,r in zip(p,box))
        assert sum(e[-1] for e in obs if dist_error(p,e)>(3*d+1)*tau)==res.bad<=xi
    else:
        assert res.bad>delta
        if run_opt:assert opt(obs,box,tau/2)>=res.bad
    if res.paths:
        e,_=compress(obs,tau)
        loads=[0]*len(e)
        for path,mass in res.paths:
            assert len(path)==len({k for i,j,k in path}) and mass>0
            assert all(a[1]==b[0] for a,b in zip(path,path[1:]))
            v=0
            for i,j,k in path:
                x,y,m,w=e[k]
                assert {i,j}=={x,y}
                v+=(m if i==x else -m)-tau
                loads[k]+=mass
            s,t=path[0][0],path[-1][1]
            assert v>(0 if s==t else box[s]+box[t])
        assert all(q<=2*H*t[3] for q,t in zip(loads,e))
        if not res.ok:assert res.bad==sum(v for _,v in res.paths)/(4*H)

def run(algorithm=align):
    align=algorithm
    rng=Random(773081)
    xi=Q(1,16);l=8;t=Q(1,64)
    n=5;box=[Q(0)]+[Q(1)]*4
    count=Counter();total=0;failing=0
    samples=[
        [(0,1,Q(0),Q(1)),(1,2,Q(0),Q(1)),(2,0,Q(1),Q(1))],
        [(0,1,Q(0),Q(2)),(1,0,Q(1),Q(1))],
        [(1,2,Q(1),Q(1)),(2,3,Q(1),Q(1)),(3,4,Q(1),Q(1))],
        [(0,1,Q(0),Q(1)),(1,2,Q(0),Q(1)),(0,2,Q(1),Q(1,10**12))],
        [(0,1,Q(1)+t,Q(1)),(1,2,Q(0),Q(1))],[]]
    for test in range(155):
        target=[Q(0)]+[Q(rng.randint(-8,8),8) for i in range(4)]
        obs=[]
        for a in range(rng.randrange(2,8)):
            i,j=rng.sample(range(n),2)
            noise=Q(rng.randint(-1,1),128)
            if test%3 and rng.randrange(3)==0:noise+=rng.choice([-1,1])*Q(rng.randint(2,9),8)
            w=Q(rng.randint(1,4),10**10 if test%4==0 and abs(noise)>t else 8)
            obs.append((i,j,target[j]-target[i]+noise,w))
        samples.append(obs)
    for obs in samples:
        res=align(obs,box,t,xi,l,fast=False)
        count[res.kind]+=1;failing+=int(not res.ok)
        verify(obs,box,t,xi,l,res,True);total+=len(res.paths)
        verify(obs,box,t,xi,l,align(obs,box,t,xi,l,True),False)
    assert all(count[a] for a in ['packing','median','rounded'])
    print('alignment instances',len(samples),'outcomes',dict(count),'paths checked',total,
          'rejections checked by subset enumeration + closure',failing)
    # A bad 3-cycle with a tiny edge is affordable, not a reason to reject.
    e=align(samples[3],box,t,xi,l,False)
    assert e.ok and e.paths
    print('cheap inconsistent edge','loss',e.bad,'paths prior to rounding',len(e.paths))
if __name__=='__main__':
    run()
    import balls
    print('Region-only variant')
    run(balls.align)
