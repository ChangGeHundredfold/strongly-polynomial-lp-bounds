"""Rational upper bounds on recursive floors. K=48, last exit shared from K+1 onward."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Enable assertions')
def costs(r,a,up,log_bounds):
    # exp(-x) >= max(0, Taylor_{61}(-x)) for every x>=0 (Taylor remainder).
    def lower_exp(x):
        assert x>=0
        p=Q(1)
        for j in range(61,0,-1):
            p=1-x*p/j
        return max(Q(0),p)
    assert 0<min(a)<=max(a)<r
    J=[up(log_bounds(Q(r)/v)[1]) for v in a]
    lmax=up(max(a)/(r-max(a)))
    floors=[up(a[0]/(r-a[0]))]
    for t in a[1:-1]:
        s=t*(1-lower_exp(r*floors[-1]))/r
        assert 0<=s<1
        floors.append(up(s/(1-s)))
    # Last bucket contains offset K+1 (child uses floor K) and all later levels.
    floors[-1]=max(floors[-1],up(a[-1]/(r-a[-1])))
    assert min(floors)>=0 and max(floors)<=lmax
    return [J[0]]+[v+r*b for v,b in zip(J[1:],floors,strict=True)],lmax
