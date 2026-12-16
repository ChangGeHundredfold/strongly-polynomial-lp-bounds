"""One-axis oracle. Integer endpoints carry a residue computed when posted.
The only table indices here are O(log N)-bit ranks. No floor of a long
scalar is taken during a query. Fractions are exact reference arithmetic.
"""
from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as Q

def integer_below(x,lo,hi):
    """Find floor of x in [lo, hi] by comparisons; bounds are short."""
    assert lo<=x<hi+1
    while lo<hi:
        m=(lo+hi+1)//2
        if m<=x:lo=m
        else:hi=m-1
    return lo

def integer_above(x,lo,hi):
    return -integer_below(-x,-hi,-lo)

@dataclass(frozen=True)
class Key:
    v:int
    r:int

def register(x,S,bits):
    """Long extraction, once per signed coordinate, not per direction."""
    assert type(bits)==int and bits>0 and S>0
    # Generate the ladder by doubling, then scan backwards. Only the
    # number of rungs is a short index. This also handles negative x.
    powers=[1]
    for _ in range(bits):
        powers.append(powers[-1]+powers[-1])
    q=-powers[-1]
    assert S*q<=x< -S*q
    for p in reversed(powers):
        if S*(q+p)<=x:q+=p
    rem=x-S*q
    r=integer_below(rem,0,S-1)
    return Key(S*q+r,r),rem-r

def merge_key(S,parts,offset=0):
    """floor, ceil of a bounded sum of registered coordinates and a short offset.
    For long offsets use a registered term. The signs can also be +/-2.
    """
    assert -4<=offset<=4
    rad=sum(abs(s) for s,_,_ in parts)+5
    d=offset+sum(s*f for s,_,f in parts)
    v=sum(s*k.v for s,k,_ in parts)
    u=sum(s*k.r for s,k,_ in parts)
    def key(delta):
        h=u+delta
        return Key(v+delta,h-S*integer_below(Q(h,S),-2*rad,2*rad))
    return key(integer_below(d,-rad,rad)),key(integer_above(d,-rad,rad))

def interpolate(left,right,j,S):
    """Integer in (left,right] at relative rank j/S. An empty gap is an atom."""
    assert 1<=j<=S and left.v<=right.v
    rm=right.r-left.r
    # Exact division. No remainder of a long scalar is requested.
    base=Q(right.v-left.v-rm,S)
    x=left.v+j*base+integer_above(Q(j*rm,S),-S,S)
    return x

class Entry:
    """Walls a, b and possibly repeated cuts. Fresh cell is (L,R]."""
    def __init__(self,cuts,S):
        self.S=S
        self.c=cuts
        self.values=[k.v for k in cuts]
        assert len(cuts)>1 and all(x<=y for x,y in zip(self.values,self.values[1:]))
        # HM uses c0=-4R-1 and c_last=4R. No cut at either wall.
        assert cuts[0].v<cuts[1].v and cuts[-2].v<cuts[-1].v
    def cdf(self,x):
        j=bisect_right(self.values,x)-1
        if j<0:return Q(0)
        if j>=len(self.c)-1:return Q(len(self.c)-1)
        return j+Q(x-self.c[j].v,self.c[j+1].v-self.c[j].v)
    def sample(self,L,R,k):
        """Return the exact mass and k equal-weight ordered samples."""
        assert self.c[0].v<=L.v<R.v<=self.c[-1].v and k>0
        f=self.cdf(L.v)
        g=self.cdf(R.v)
        assert g>f
        out=[]
        for a in range(k):
            target=f+Q(2*a+1,2*k)*(g-f)
            i=integer_above(target,1,len(self.c)-1)
            x,y=self.c[i-1:i+1]
            if x.v==y.v:
                z=x.v
            else:
                left=max(L,x,key=lambda p:p.v)
                right=min(R,y,key=lambda p:p.v)
                assert left.v<right.v
                # Conditional fraction WITHIN the intersection, even when
                # an endpoint chops off nearly all of a very long gap.
                u=((target-i+1)*(y.v-x.v)-(left.v-x.v))/(right.v-left.v)
                j=integer_above(self.S*u,1,self.S)
                z=interpolate(left,right,j,self.S)
            assert L.v<z<=R.v and (not out or z>=out[-1])
            out.append(z)
        return g-f,out
