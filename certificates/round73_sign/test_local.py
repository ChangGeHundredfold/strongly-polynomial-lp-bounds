"""Exact finite adversarial tests. The slow direct oracles may use integer division."""
from itertools import combinations_with_replacement,product
from random import Random
from bisect import bisect_right
from fractions import Fraction as Q
from math import floor,ceil
from quantile import Entry,Key,register,merge_key
if not __debug__:raise RuntimeError("use assertions")
rng=Random(731224)
def pair(x,S):
    return Key(x,x%S)

def compare(c,L,R,S,k,small):
    obj=Entry([pair(x,S) for x in c],S)
    mass,xs=obj.sample(pair(L,S),pair(R,S),k)
    def direct(t):
        return sum((Q(max(0,min(y,t)-max(x,L)),y-x) if y>x else int(L<y<=t)
                    for x,y in zip(c,c[1:])),Q(0))
    assert mass==direct(R)
    knots=sorted({L,R}|{z for z in c+xs if L<z<=R}|{z-1 for z in c+xs if L<z<=R})
    if small:knots=list(range(L,R+1))
    errs=[abs(direct(z)/mass-Q(bisect_right(xs,z),k)) for z in knots]
    err=max(errs)
    assert err<=Q(1,2*k)+Q(1,S)
    return err

def gaps():
    n=m=0;worst=Q(0)
    for l in range(5):
        for raw in combinations_with_replacement(range(-2,3),l):
            c=[-3,*raw,3]
            for L in range(-3,3):
                for R in range(L+1,4):
                    for k in (1,3,8):
                        e=compare(c,L,R,4*k,k,True);n+=1
                        worst=max(worst,k*e)
    print('exhaustive cells',n,'max k * CDF error',worst)
    for bits in (256,4096,16384):
        T=1<<bits
        c=[-T-1,-T,-T,-T+2,-T+3,-53,-3,-1,-1,-1,0,1,5,T//7,T-3,T-1,T]
        pool=c+[T//7-1,-T//3,22,-T+1,3,T-2,T//7+1]
        for _ in range(20):
            L,R=sorted(rng.sample(sorted(set(pool)),2))
            for k in (3,9):
                compare(c,L,R,4*k,k,False);m+=1
    print('huge cells',m,'max bits',bits)
def postings():
    n=0
    for bits in [8,260,4096]:
        for S in (12,32,128):
            xs=[Q(a,7) for a in (-1,0,3,7,8)]+[Q(s*(1<<bits)+j,5) for s in (-1,1) for j in (-3,0,4)]
            reg={x:register(x,S,bits) for x in xs}
            for a,b,c in product(xs,repeat=3):
                off=rng.choice([Q(-1,608),0,Q(3,5)])
                signs=rng.choice([(1,-1,1),(-1,-1,-1),(2,0,-1)])
                z=off+sum(s*x for s,x in zip(signs,(a,b,c)))
                p=merge_key(S,[(s,*reg[x]) for s,x in zip(signs,(a,b,c))],off)
                assert p==(pair(floor(z),S),pair(ceil(z),S))
                n+=1
    print('registered postings, signed pullbacks',n)

def scales():
    # Manufacture local carry defects and independently vary the comparison
    # point. The actual tiny constants are checked symbolically in the note.
    n=0
    for B,L,b in product((4,16,256,4096),(0,1,5,20),(32,64)):
        eps=Q(1,100000*B*b*(L+3))
        for _ in range(50):
            f=[Q(10000+rng.randint(1,100))]
            for j in range(L):
                f.append(B*f[-1]+eps*f[0]*rng.choice((-1,0,1)))
            v=f[L]/B**L
            unit=(f[0]+eps*f[0]*rng.choice((-1,1)))/b
            for j,t in enumerate(f):assert abs(t-B**j*v)<=eps*f[0]/(B-1)
            d=[rng.randint(-2*(B-1),2*(B-1)) for j in f]
            a=rng.randint(-b,b)
            delta=sum(u*t for u,t in zip(d,f))+a*unit
            c=sum(u*B**j for j,u in enumerate(d))+Q(a,b)
            assert abs(delta-c*v)<v/(100*b)
            n+=1
    print('carry chains',n)
if __name__=='__main__':
    postings();scales();gaps()
