"""Grow only the settled part of each shortest-path tree.
A pass produces a usable price or a short obstruction. No all-pairs DP.
"""
from align import Q,compress,dist_error,Result,lg,params,forest_guess
from collections import defaultdict
from heapq import heappush,heappop


def tree_path(parent,i,j):
    # Oriented from i to j. Delete the common suffix towards the root.
    def chain(v):
        out=[]
        while v in parent:
            u,k=parent[v]
            out.append((v,u,k))
            v=u
        return out
    a,b=chain(i),chain(j)
    while a and b and a[-1]==b[-1]:
        a.pop()
        b.pop()
    return a+[(v,u,k) for u,v,k in reversed(b)]


def region_pass(edges,length,box,tau,l):
    d=len(box)
    rem=set(range(d));p=[None]*d
    potential=sum((w*length[k] for k,(_,_,_,w) in enumerate(edges)),Q(0))
    count=0
    while rem:
        g=defaultdict(list);ind=[]
        for k,(u,v,m,w) in enumerate(edges):
            if u in rem and v in rem:
                g[u].append((v,k,m));g[v].append((u,k,-m));ind.append(k)
        s=min(rem);D={s:Q(0)};pi={s:Q(0)}
        heap=[(Q(0),s)];parent={};ball=set()
        while True:
            du,u=heappop(heap)
            assert du==D[u] and u not in ball and du<Q(1,32)
            ball.add(u)
            count+=1
            for v,k,m in g[u]:
                z=du+length[k]
                if v not in D or z<D[v]:
                    D[v]=z;pi[v]=pi[u]+m;parent[v]=(u,k)
                    heappush(heap,(z,v))
            while heap and (heap[0][1] in ball or D[heap[0][1]]!=heap[0][0]):
                heappop(heap)
            r=min(Q(1,32),heap[0][0] if heap else Q(1,32))
            if r==du:continue
            vol=potential/d;cut=0
            for k in ind:
                u,v,_,w=edges[k]
                if u not in ball:u,v=v,u
                if u not in ball:continue
                if v in ball:vol+=length[k]*w
                else:cut+=w;vol+=(r-D[u])*w
            if cut<=64*l*vol:break
            assert r<Q(1,32)
        # An interval miss supplies the direction with positive path sum.
        a=max(ball,key=lambda v:-box[v]-pi[v])
        b=min(ball,key=lambda v: box[v]-pi[v])
        lo=-box[a]-pi[a];hi=box[b]-pi[b]
        if lo-hi>d*tau:
            return None,tree_path(parent,a,b),count
        for k in ind:
            i,j,m,w=edges[k]
            if i not in ball or j not in ball or length[k]>Q(1,8):continue
            diff=pi[j]-pi[i]-m
            if abs(diff)>d*tau:
                if diff<0:i,j=j,i
                return None,tree_path(parent,i,j)+[(j,i,k)],count
        off=(lo+hi)/2
        for i in ball:p[i]=min(box[i],max(-box[i],pi[i]+off))
        rem-=ball
    assert count==d
    return tuple(p),None,count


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
        assert sum(w*b for b,(_,_,_,w) in zip(length,edges))<xi/(1024*l)
        p,arc,count=region_pass(edges,length,box,tau,l)
        assert count<=d
        if arc is None:
            assert lost(p)<=xi
            return Result(p,'rounded',lost(p),tuple(paths))
        assert sum(length[k] for i,j,k in arc)<Q(1,4)
        v=min(edges[k][3] for _,_,k in arc)
        paths.append((arc,v));total+=v
        for _,_,k in arc:
            length[k]*=1+v/edges[k][3]
            assert length[k]<=1
        assert len(paths)<=len(edges)*H
        if total>xi/(1024*l):
            assert total/(4*H)>delta
            return Result(None,'packing',total/(4*H),tuple(paths))
