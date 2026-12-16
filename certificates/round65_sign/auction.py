"""Two nested prefix restrictions for balanced assignment. Pure scalar reference.
Lists model data on tape. Dicts model fixed joins, always implementable by sorting.
With audit=True rebuilds the complete residual graph for each comparison.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import groupby

if not __debug__:
    raise RuntimeError("Enable assertions")

def first(rows, count, by_pair=True):
    """An arc is (tail, head, base_cost, move); the last field holds its origin."""
    if by_pair:
        order = lambda e: (e[0],e[1],e[2],e[3][:3])
        key = lambda e: e[:2]
    else:
        order = lambda e: (e[0],e[2],e[1])
        key = lambda e: e[0]
    return [e for _,it in groupby(sorted(rows,key=order),key)
            for e in list(it)[:count]]

def shortest(V, edges, start, end, meter=None):
    """Exact capped distances on a graph with at most one arc per ordered pair."""
    if meter is None: meter=Counter()
    assert start in V and end in V and all(e[2]>=0 for e in edges)
    settled={start:0}
    parent={}
    def phase(prefix, size):
        if end in settled: return
        meter["path_records"]+=len(prefix)
        if size==1:
            crossing=((settled[u]+c,v,u,change) for u,v,c,change in prefix
                      if u in settled and v not in settled)
            d,v,u,change=min(crossing,key=lambda t:t[:3])
            settled[v]=d
            parent[v]=(u,change)
            return
        left=size//2
        phase(first(prefix,left,False),left)
        if end in settled: return
        right=first([e for e in prefix if e[1] not in settled],size-left,False)
        phase(right,size-left)
    if start!=end:
        phase([e for e in edges if e[1]!=start],len(V)-1)
    cap=settled[end]
    d={v:settled.get(v,cap) for v in V}
    assert all(d[v]<=d[u]+c for u,v,c,_ in edges)
    path=[]
    v=end
    while v!=start:
        v,change=parent[v]
        path.append(change)
    return d,path[::-1]

def compress(game):
    assert game[0]==(0,0)
    bids={}
    for u,b in game:
        if u not in bids or b>bids[u]: bids[u]=b
    assert bids[0]==0
    return tuple(sorted(bids.items()))

def arcs(record):
    """record = (id, reflection, held option, compressed game)."""
    g,s,i,game=record
    u,b=game[i]
    for j,(v,a) in enumerate(game):
        if i==j:continue
        tail,head = (u,v) if s==1 else (-v,-u)
        yield tail,head,b-a,(g,s,j,game)

def apply(rows, changes):
    # Merge changed holders, suppressing *all* old records for a touched holder.
    last={r[:2]:r for r in changes}
    return ([e for e in rows if e[3][:2] not in last] +
            [e for r in last.values() for e in arcs(r)])

def solve(games,n,audit=False):
    games=[compress(g) for g in games]
    V=list(range(-n,n+1))
    price=dict.fromkeys(V,0)
    meter=Counter()
    holders={}
    def full():
        return [e for r in holders.values() for e in arcs(r)]
    def best(game,s):
        return max(range(len(game)),key=lambda i:game[i][1]-s*price[s*game[i][0]])
    def step(rows,g):
        nonlocal price
        game=games[g]
        incoming=[(g,s,best(game,s),game) for s in (1,-1)]
        start=game[incoming[0][2]][0]
        end=-game[incoming[1][2]][0]
        edges=first(apply(rows,incoming),1)
        if audit:
            assert edges==first(apply(full(),incoming),1)
        graph=[(u,v,b+price[v]-price[u],move) for u,v,b,move in edges]
        d,moves=shortest(V,graph,start,end,meter)
        assert len(set(e[:2] for e in moves))==len(moves)
        price={u:price[u]+d[0]-d[u] for u in V}
        meter['switches']+=len(moves)
        meter['steps']+=1
        if audit:
            lost=Counter()
            for r in moves:
                if r[:2] in holders:
                    lost.update(e[:2] for e in arcs(holders[r[:2]]))
            maximum=max(lost.values(),default=0)
            assert maximum<=2
            meter['twice']+=int(maximum==2)
            for r in incoming+moves: holders[r[:2]]=r
            bal=dict.fromkeys(V,0)
            for _,s,i,h in holders.values():
                u,b=h[i]
                bal[s*u]+=s
                j=best(h,s)
                assert b-s*price[s*u]==h[j][1]-s*price[s*h[j][0]]
            assert not any(bal.values())
        return incoming+moves
    def batch(rows,begin,length):
        assert length>0
        if audit:assert rows==first(full(),2*length)
        meter['market_records']+=len(rows)
        if length==1:return step(rows,begin)
        half=length//2
        prefix=batch(first(rows,2*half),begin,half)
        changed=apply(rows,prefix)
        meter['merged_records']+=len(changed)
        suffix=batch(first(changed,2*(length-half)),begin+half,length-half)
        return prefix+suffix
    if games:
        history=batch([],0,len(games))
        final={r[:2]:r for r in history}
        assert len(final)==2*len(games)
    else:final={}
    y={u:Q(price[u]-price[-u],2) for u in V}
    value=sum(max(b-y[u] for u,b in h) for h in games)
    balanced=dict.fromkeys(V,0)
    dual=0
    for _,s,i,h in final.values():
        u,b=h[i]
        balanced[s*u]+=s
        dual+=b
        assert b-s*price[s*u]==max(a-s*price[s*v] for v,a in h)
    assert 2*value==dual and not any(balanced.values())
    return y,value,meter
