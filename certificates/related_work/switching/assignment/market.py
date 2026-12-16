"""Exact small-instance tests of the temporary pricing lemma.

The Python containers are a reference implementation, not the tape model.
The shortest path routine deliberately only relaxes a short list per
extraction. The static switch index stores short ranks, not prices.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")


def ceil_sqrt(n):
    return 1+isqrt(n-1)


def blocked(vertices, edges, source, target, width):
    """Cap distances at target. Each phase examines k cheapest outgoing
    arcs per vertex into vertices unsettled at phase start."""
    assert width >= 1
    exact, pred = {}, {}
    while target not in exact:
        rem = set(vertices) - exact.keys()
        trial = {source: (0, None)} if source in rem else {}
        prefix = {u: [] for u in rem}
        for (u,v), (c, move) in edges.items():
            assert c >= 0
            if v not in rem:
                continue
            if u in exact:
                z = exact[u]+c
                if v not in trial or trial[v][0] > z:
                    trial[v] = z, (u, move)
            else:
                prefix[u].append((c, v, move))
        for u in rem:
            prefix[u] = sorted(prefix[u])[:width]
        for _ in range(min(width,len(rem))):
            assert trial
            u = min(trial, key=lambda v: (trial[v][0], v))
            d, p = trial.pop(u)
            exact[u] = d
            pred[u] = p
            if u == target:
                break
            for c,v,move in prefix[u]:
                if v not in exact and (v not in trial or trial[v][0] > d+c):
                    trial[v] = d+c, (u, move)
    cap = exact[target]
    dist = {u: exact.get(u, cap) for u in vertices}
    assert dist[source] == 0
    assert all(dist[v] <= dist[u]+c for (u,v),(c,_) in edges.items())
    moves = []
    v = target
    while v != source:
        u, move = pred[v]
        c, m = edges[u,v]
        assert m == move and dist[v] == dist[u]+c
        moves.append(move)
        v = u
    return dist, moves


class Index:
    """One static binary tree per ordered pair. Roots give the active minima."""
    def __init__(self, games):
        queues = {}
        self.groups = {}
        self.values = {}
        self.addr = {}
        self.active = {}
        self.choice = {}
        self.touches = 0
        for g, options in enumerate(games):
            for s in (1,-1):
                for i, (u,b) in enumerate(options):
                    key = (g,s,i)
                    self.groups[key] = []
                    for j,(v,a) in enumerate(options):
                        edge = (u,v) if s == 1 else (-v,-u)
                        if u == v:
                            continue
                        queues.setdefault(edge,[]).append((b-a,g,s,i,j))
        for edge, items in queues.items():
            k = 1 << (len(items)-1).bit_length()
            self.values[edge] = sorted(items)
            self.active[edge] = [len(items)]*(2*k)
            for pos, (_,g,s,i,j) in enumerate(self.values[edge]):
                self.addr[g,s,i,j] = edge, k+pos, pos
                self.groups[g,s,i].append((g,s,i,j))

    def set_choice(self, g, s, j):
        start = self.choice.get((g,s))
        for i in (start,j):
            if i is None:
                continue
            for ref in self.groups[g,s,i]:
                edge, l, rank = self.addr[ref]
                t = self.active[edge]
                t[l] = rank if i == j else len(self.values[edge])
                while l > 1:
                    l //= 2
                    t[l] = min(t[2*l], t[2*l+1])
                    self.touches += 1
        self.choice[g,s] = j

    def arcs(self, P):
        for (u,v), tree in self.active.items():
            z = tree[1]
            values = self.values[u,v]
            if z < len(values):
                cost,g,s,i,j = values[z]
                assert self.choice[g,s] == i
                yield (u,v), (cost+P[v]-P[u], (g,s,j))


def solve(games,n):
    V = list(range(-n,n+1))
    P = dict.fromkeys(V,0)
    idx = Index(games)
    def value(g,s,i):
        u,b = games[g][i]
        return b-s*P[s*u]
    def best(g,s):
        return max(range(len(games[g])),key=lambda i: value(g,s,i))
    switches = 0
    for g, game in enumerate(games):
        assert game[0] == (0,0)
        for s in (1,-1):
            idx.set_choice(g,s,best(g,s))
        a,b = game[idx.choice[g,1]][0], -game[idx.choice[g,-1]][0]
        E = dict(idx.arcs(P))
        d,path = blocked(V,E,a,b,ceil_sqrt(len(V)))
        assert len({(l,s) for l,s,_ in path}) == len(path)
        P = {u:P[u]+d[0]-d[u] for u in V}
        for l,s,j in path:
            idx.set_choice(l,s,j)
        switches += len(path)
        balance = dict.fromkeys(V,0)
        for (l,s),j in idx.choice.items():
            assert value(l,s,j) == value(l,s,best(l,s))
            balance[s*games[l][j][0]] += s
        assert not any(balance.values())
    y = {u:Q(P[u]-P[-u],2) for u in V}
    optimum = sum(max(b-y[u] for u,b in game) for game in games)
    assert 2*optimum == sum(games[g][i][1] for (g,s),i in idx.choice.items())
    return y, optimum, switches


def brute(games,n):
    """Exhaust all assignments of the doubled records, tracking excess."""
    base = (0,)*(2*n+1)
    values = {base:0}
    for game in games:
        nxt = {}
        for (u,b),(v,a) in product(game,repeat=2):
            for state,profit in values.items():
                key = list(state)
                key[n+u] += 1
                key[n-v] -= 1
                k = tuple(key)
                nxt[k] = max(nxt.get(k,profit+b+a),profit+b+a)
        values = nxt
    return Q(values[base],2)


def test():
    rng = Random(301986)
    count = checks = traversals = exhaustive = 0
    for n in (1,2,3,5,9):
        for t in range(65):
            k = 3 if t < 12 else rng.randint(4,22)
            games = []
            for _ in range(k):
                game = [(0,0)]
                for _ in range(rng.randint(1,6)):
                    a = rng.choice([-1,1])*rng.randint(1,n)
                    c = rng.randint(-3,5)
                    if t%7 == 0:
                        c *= 2**160
                    game.append((a,c))
                games.append(game)
            y, val, moves = solve(games,n)
            traversals += moves
            if n<=3 and k<=3:
                assert val == brute(games,n)
                exhaustive += 1
            vectors = (product((-1,0,1),repeat=n) if n<=3 else
                       [tuple(rng.randint(-1,1) for _ in range(n)) for _ in range(16)])
            for vec in vectors:
                v = {a: (vec[a-1] if a>0 else -vec[-a-1] if a<0 else 0) for a in y}
                # Maximize the gain even among ties at the perturbed price.
                for eps in (Q(1,16*n),Q(1,2)):
                    gain = sum(max((b-y[u]-eps*v[u],v[u]) for u,b in game)[1]
                               for game in games)
                    assert gain <= 0
                    checks += 1
            count += 1
    print("balanced markets",count,"switches",traversals,
          "brute optimum checks",exhaustive,"perturbations",checks)
    paths = 0
    for n in range(2,29):
        V = list(range(n))
        for t in range(45):
            e = {(u,v):(rng.randrange(8), (u,v)) for u in V for v in V
                 if u != v and (v == u+1 or rng.randrange(5) == 0)}
            d,p = blocked(V,e,0,n-1,rng.randint(1,n))
            x = [10**6]*n
            x[0] = 0
            for _ in range(n-1):
                for (u,v),(c,_) in e.items():
                    x[v] = min(x[v],x[u]+c)
            assert [d[u] for u in V] == [min(a,x[-1]) for a in x]
            paths += 1
    print("capped distance vectors checked against Bellman-Ford",paths)


if __name__ == "__main__":
    test()
