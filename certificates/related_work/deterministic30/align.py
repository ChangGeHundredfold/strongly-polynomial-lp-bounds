"""Deterministic weighted difference alignment and checkable alternatives.
Each observation (i,j,a,w) asks p[j]-p[i] close to a. Ground is vertex 0.
Python lists serve as a reference, not as a random-access claim for M0.
"""
from fractions import Fraction as Q
from dataclasses import dataclass
from heapq import heappush,heappop
from collections import defaultdict

def ceil(x):return -(-x.numerator//x.denominator)
def lg(n):return (int(n)-1).bit_length()
def params(l,xi):
    z=Q(xi)/(65536*l)
    H=lg(ceil(1/z))
    return z,H,Q(xi)/(4096*l*H)

@dataclass(frozen=True)
class Result:
    point:object
    kind:str
    bad:Q
    paths:tuple
    @property
    def ok(self):return self.point is not None

def compress(obs,tau):
    groups=defaultdict(list)
    for i,j,a,w in obs:
        assert i!=j and w>0
        if i>j:i,j,a=j,i,-a
        groups[i,j].append((Q(a),Q(w)))
    out=[];bad=Q(0)
    for (i,j),vals in sorted(groups.items()):
        mass=sum(w for a,w in vals)
        accu=0
        for med,w in sorted(vals):
            accu+=w
            if 2*accu>=mass:break
        bad+=sum(w for a,w in vals if abs(a-med)>tau)
        out.append((i,j,med,mass))
    return out,bad

def dist_error(p,e):
    i,j,a,w=e
    return abs(p[j]-p[i]-a)

def simplify(path,c):
    # path is a list of directed arcs (i,j,edge index).
    if not path:return []
    chain=[];vertices=[path[0][0]]
    for arc in path:
        i,j,k=arc
        assert vertices[-1]==i
        if j in vertices:
            a=vertices.index(j)
            cycle=chain[a:]+[arc]
            if sum(c[x,y] for x,y,_ in cycle)>0:return cycle
            chain=chain[:a];vertices=vertices[:a+1]
        else:
            chain.append(arc)
            vertices.append(j)
    return chain

def conflict(edges,length,box,tau):
    d=len(box)
    c={};arcs=[]
    for k,(i,j,m,w) in enumerate(edges):
        q=ceil(16*d*length[k])
        if q<=8*d:
            arcs.extend([(i,j,k,q),(j,i,k,q)])
            c[i,j]=m-tau;c[j,i]=-m-tau
    for s in range(d):
        best={(s,0):Q(0)};prev={}
        for t in range(1,8*d+1):
            for i,j,k,q in arcs:
                if q>t or (i,t-q) not in best:continue
                new=best[i,t-q]+c[i,j]
                if (j,t) in best and best[j,t]>=new:continue
                best[j,t]=new;prev[j,t]=(i,k,q)
                if new>(0 if s==j else box[s]+box[j]):
                    v=j;a=t;path=[]
                    while a:
                        u,e,b=prev[v,a]
                        path.append((u,v,e))
                        a-=b;v=u
                    assert v==s
                    simpler=simplify(path[::-1],c)
                    assert simpler and len({k for _,_,k in simpler})==len(simpler)
                    f,g=simpler[0][0],simpler[-1][1]
                    assert sum(c[x,y] for x,y,_ in simpler)>(0 if f==g else box[f]+box[g])
                    assert sum(length[k] for _,_,k in simpler)<=Q(1,2)
                    return tuple(simpler)
    return None

def forest_guess(edges,box):
    d=len(box);g=[[] for _ in box]
    for i,j,m,w in edges:
        g[i].append((j,m));g[j].append((i,-m))
    p=[None]*d
    for s in range(d):
        if p[s] is not None:continue
        p[s]=Q(0);order=[s]
        for u in order:
            for v,m in g[u]:
                if p[v] is None:p[v]=p[u]+m;order.append(v)
        lo=max(-box[v]-p[v] for v in order)
        hi=min(box[v]-p[v] for v in order)
        t=(lo+hi)/2
        for v in order:p[v]=min(box[v],max(-box[v],p[v]+t))
    return tuple(p)

def rounded(edges,length,box,tau,l):
    d=len(box);rem=set(range(d));p=[None]*d
    potential=sum((w*length[k] for k,(_,_,_,w) in enumerate(edges)),Q(0))
    while rem:
        g=defaultdict(list);ind=[]
        for k,(u,v,m,w) in enumerate(edges):
            if u in rem and v in rem:
                g[u].append((v,k,m));g[v].append((u,k,-m));ind.append(k)
        s=min(rem);D={s:Q(0)};pi={s:Q(0)}
        heap=[(Q(0),s)]
        while heap:
            du,u=heappop(heap)
            if du>D[u]:continue
            for v,k,m in g[u]:
                z=du+length[k]
                if v not in D or z<D[v]:
                    D[v]=z;pi[v]=pi[u]+m
                    heappush(heap,(z,v))
        for r in sorted({Q(1,32)}|{a for a in D.values() if 0<a<Q(1,32)}):
            ball={i for i in D if D[i]<r}
            vol=potential/d;cut=0
            for k in ind:
                u,v,_,w=edges[k]
                if u not in ball:u,v=v,u
                if u not in ball:continue
                if v in ball:vol+=length[k]*w
                else:cut+=w;vol+=(r-D[u])*w
            if cut<=64*l*vol:break
        else:raise AssertionError("region bound")
        lo=max(-box[i]-pi[i] for i in ball)
        hi=min(box[i]-pi[i] for i in ball)
        assert lo-hi<=d*tau
        off=(lo+hi)/2
        for i in ball:p[i]=min(box[i],max(-box[i],pi[i]+off))
        for k in ind:
            i,j,m,w=edges[k]
            if i in ball and j in ball and length[k]<=Q(1,8):
                assert dist_error(p,edges[k])<=3*d*tau
        rem-=ball
    return tuple(p)

def align(obs,box,tau,xi,l,fast=True):
    obs=list(obs);box=list(map(Q,box));tau=Q(tau);xi=Q(xi)
    d=len(box)
    assert box[0]==0 and min(box)>=0 and tau>0 and 0<xi<1 and l>=lg(2*d)
    assert sum(e[3] for e in obs)<=28
    z,H,delta=params(l,xi)
    edges,bad=compress(obs,tau)
    if bad>xi/2:return Result(None,'median',bad/2,())
    def lost(p):
        assert all(abs(x)<=b for x,b in zip(p,box))
        return sum((e[3] for e in obs if dist_error(p,e)>(3*d+1)*tau),Q(0))
    if fast:
        p=forest_guess(edges,box)
        if lost(p)<=xi:return Result(p,'forest',lost(p),())
    length=[z]*len(edges);paths=[];total=Q(0)
    while True:
        arc=conflict(edges,length,box,tau)
        if not arc:break
        v=min(edges[k][3] for _,_,k in arc)
        paths.append((arc,v));total+=v
        for _,_,k in arc:
            length[k]*=1+v/edges[k][3]
            assert length[k]<=1
        assert len(paths)<=len(edges)*H
        if total>xi/(1024*l):
            assert total/(4*H)>delta
            return Result(None,'packing',total/(4*H),tuple(paths))
    assert sum(w*b for b,(_,_,_,w) in zip(length,edges))<xi/(1024*l)
    p=rounded(edges,length,box,tau,l)
    assert lost(p)<=xi
    return Result(p,'rounded',lost(p),tuple(paths))
