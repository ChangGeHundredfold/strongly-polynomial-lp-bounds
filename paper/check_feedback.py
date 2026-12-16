"""Exact finite regression checks for Sections 9 and 11."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions")
assert F(1,2)+F(1,32)+F(1,16)+F(5,128)==F(81,128)
assert F(1,8)-1+F(3,256)+F(2,1024) < -F(1,2)
assert (F(1,4)-F(1,16))**2 > F(1,32)
count = 0
for j in range(13):
    L = 2**j
    for z in range(16*L+4):
        inc = sum(-128*(j+1)*r if z > 16*r+2 else min(8*r,z+2)
                  for r in (2**i for i in range(j+1)))
        assert inc*L <= (2*L-1)*128*(j+1)
        count += 1
print("radius choices", count)

# Equal atoms with ties. Enumerate uniform sign intervals exactly.
count = 0
for cuts in product(range(5), repeat=3):
    p = [sum(x>t for x in cuts) for t in range(5)]
    for ds in product(range(5), repeat=3):
        order = sorted(ds, reverse=True)
        for t,m in enumerate(p):
            for u in range(m+1,4):
                assert all(p[d]<u for d in ds if d>=t)
            if not m:
                continue
            lengths = [sum(d>t and p[d]<u for d in ds) for u in range(1,m+1)]
            for i,d in enumerate(order):
                assert sum(n<=i for n in lengths)==p[max(t,d)]
            count += 1
print("conditional prefix laws",count)

rng = Random(2870)
for s in range(1,14):
    for U in (1,5,2**31):
        T=s*U**2
        Z=2**((2*T).bit_length())
        A,B=([[rng.randint(-U,U) for j in range(s)] for i in range(s)] for _ in range(2))
        x=sum(sum(A[i][t]*Z**i for i in range(s))*
              sum(B[t][j]*Z**(s*j) for j in range(s)) for t in range(s))
        x+=T*sum(Z**h for h in range(s*s))
        for h in reversed(range(s*s)):
            i,j=h%s,h//s
            lo,hi=0,2*T+1
            power=Z**h
            while hi-lo>1:
                mid=(lo+hi)//2
                if mid*power<=x:
                    lo=mid
                else:
                    hi=mid
            assert lo-T==sum(A[i][t]*B[t][j] for t in range(s))
            x-=lo*power
        assert x==0
print("PASS: feedback constants, radii, ranks and 39 signed products")

# Compare the discrete potential directly with the selected affine piece.
# Use nonmonotone weights with positive prefix sums and repeated entities.
weights = [F(3,4),-F(1,4),F(1,2)]
k,U = len(weights),sum(map(abs,weights))
for case in range(240):
    B = 2**(case%4)
    names = (0,1,case%2)
    signs = [rng.choice((-1,1)) for _ in names]
    bids = [F(rng.randint(-3,3),2) for _ in names]
    R = F(rng.randint(1,8),2)
    d = [F(rng.randint(-2,2),4) for _ in range(2)]
    w = [F(rng.randint(-4,4),32) for _ in range(2)]
    norm = sum((F(1,2)+U*names.count(i))*w[i]**2 for i in range(2))
    err = 0
    for z in product(range(B),repeat=2):
        base = [b-s*(R*d[i]+F(z[i],B)) for i,s,b in zip(names,signs,bids)]
        shift = [-s*R*w[i] for i,s in zip(names,signs)]
        end = [b+t for b,t in zip(base,shift)]
        def value(v):
            return sum(u*max(0,b) for u,b in zip(weights,sorted(v,reverse=True)))
        order = sorted(range(k),key=base.__getitem__,reverse=True)
        slope = sum(u*shift[i] for u,i in zip(weights,order) if base[i]>0)
        err += (value(end)-value(base)-slope)/(R*B**2)
    assert max(0,abs(err)-4*k*R*norm)**2 <= 16*k**3*U*norm/B**2
print("PASS: 240 exact discrete descent checks")
