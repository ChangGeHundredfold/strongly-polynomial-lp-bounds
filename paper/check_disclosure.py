"""Exact small-instance tests for the delayed-disclosure proof, not a tape timing test."""
from fractions import Fraction as Q
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def gaps(cuts):
    walls = sorted({0, 8, *cuts})
    return list(zip(walls, walls[1:]))


def auxiliary_check():
    # The two axes can be arbitrarily correlated in the entering law.
    masks = [set(i+1 for i in range(7) if code >> i & 1) for code in range(128)]
    rng = Random(2807)
    cells = [(x,y) for x in range(1,9) for y in range(1,9)]
    replacements = 0
    for _ in range(512):
        history = [rng.choice(masks) for _ in range(2)]
        visible = [h & rng.choice(masks) for h in history]
        hidden = [h-v for h,v in zip(history,visible)]
        fresh = [rng.choice(masks) for _ in range(2)]
        old, gains = {}, {}
        def signature(e, cuts):
            return tuple(sum(z<=c for c in axis) for z,axis in zip(e,cuts))
        for e in cells:
            old.setdefault(signature(e,history),rng.randrange(1,80))
            gains.setdefault(signature(e,fresh),Q(rng.randrange(1,17),4))
        for box in product(*map(gaps,visible)):
            axes = [range(lo+1,hi+1) for lo,hi in box]
            replace = any(any(lo<t<hi for t in hidden[i]) and
                          any(lo<t<hi for t in fresh[i])
                          for i,(lo,hi) in enumerate(box))
            replacements += replace
            w = f = joint = size = 0
            for e in product(*axes):
                a = old[signature(e,history)]
                b = Q(1,4) if replace else gains[signature(e,fresh)]
                w += a
                f += b
                joint += a*b
                size += 1
            assert joint*size == w*f
    assert replacements > 0
    print('PASS: 512 product partitions, replaced boxes', replacements)


def directory_check():
    rng = Random(19057)
    services = 0
    for trial in range(32):
        h, horizon = 3, 8
        ids = list(range(500))
        full = {i:rng.randrange(0,15) for i in ids}
        next_id = len(ids)
        order = lambda counts: sorted(counts,key=lambda i:(-counts[i],i))
        for epoch in range(5):
            frozen = full.copy()
            # At most 12 increment keys, h deletions and 2h births per packet.
            capacity = horizon*(12+3*h)+h
            pool = {i:frozen[i] for i in order(frozen)[:capacity]}
            touched = set()
            for packet in range(horizon):
                for j in range(12):
                    i = rng.choice(list(full))
                    pool.setdefault(i,frozen.get(i,0))
                    full[i] += 1
                    pool[i] += 1
                    touched.add(i)
                chosen = order(pool)[:h]
                assert chosen == order(full)[:h]
                services += 1
                for i in chosen:
                    del pool[i],full[i]
                    touched.add(i)
                    for _ in range(2):
                        pool[next_id] = full[next_id] = 0
                        touched.add(next_id)
                        next_id += 1
                # Interrupt at this prefix. Reconstruct from immutable and tentative lists.
                merged = {i:n for i,n in frozen.items() if i not in touched}
                merged.update(pool)
                assert merged == full
    print('PASS: counter services and prefix merges',services)


def prefix_check():
    # Inner exits expand inside an outer product. Pending factors are uncommitted.
    count = 0
    for factors in product((Q(1,2),Q(1),Q(2)),repeat=4):
        for roles in product(range(3),repeat=4):
            for stop in range(5):
                def execute(aux):
                    outer = Q(1)
                    for start in range(0,stop,2):
                        inner = Q(1)
                        for j in range(start,min(stop,start+2)):
                            inner *= Q(1,2) if aux and roles[j] else factors[j]
                        if start+2 <= stop:
                            if not aux:
                                inner /= 4**roles[start:start+2].count(1)
                            inner = (2+inner)/3
                        outer *= inner
                    if stop == 4:
                        if not aux:
                            outer /= 4**roles.count(2)
                        outer = (1+outer)/2
                    return outer
                pending = roles[:stop].count(2) + (stop%2 and roles[stop-1]==1)
                assert execute(False) <= execute(True)*(1 if stop==4 else 4**pending)
                count += 1
    print('PASS: nested affine exit and prefix inequalities',count)


if __name__ == '__main__':
    auxiliary_check()
    directory_check()
    prefix_check()
