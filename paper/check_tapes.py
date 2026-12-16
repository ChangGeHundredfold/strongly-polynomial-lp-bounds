"""Exact exponents for the sequential history construction in Appendix E."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal
import json
root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")
def dec(q):
    return format(Decimal(q.numerator)/Decimal(q.denominator), 'f')
def check():
    table = []
    failures = []
    trimmed = []
    cutoff = Q("12.264")
    cap = Q("8.265")
    assert cutoff-4 < cap and 3+cap/2 == Q("7.1325")
    start = Q(0)
    for i, row in enumerate((root/'rows.tex').read_text().splitlines()):
        tag, k, _, x = row.rstrip("\\").split(" & ")
        x, k = Q(x), Q(k)
        assert start < x
        budget = k+Q("0.0000002")
        assert x+budget+4 == Q("28.70257390")
        live = max(Q("14.265"),x+4) if x<=Q("12.264") else x
        cost = max(Q(6),3+live/2)
        revised = cost if x <= cutoff else max(Q(6),3+cap/2)
        if start <= cutoff:
            # The retention rule jumps down immediately after the cutoff.
            near = max(Q('14.265'),4+min(x,cutoff))
            cost = max(cost,3+near/2)
            revised = max(revised,3+near/2)
            assert i < 13 and revised <= budget
        if i >= 17:
            assert start > cutoff and start > Q('7.99')
        start = x
        if revised > budget:
            trimmed.append(tag)
        if cost>budget:
            failures.append(tag)
        if i>=13:
            table.append(' & '.join((tag,dec(x),dec(budget),dec(cost)))+r"\\")
    assert failures==['t10','c9',r'c7\_8','c7','S7','S5']
    assert 4+x+cost==Q("36.55386055")
    assert i == 19 and trimmed == ['c7','S7','S5']
    assert (root/"tape_rows.tex").read_text().splitlines()==table
    print("PASS: archive estimates fit 14 rows. Above budget:",*failures)
    print("PASS: revised estimates fit 17 rows. Above budget:",*trimmed)
def delayed():
    # For rational p/1000 compare integer powers without logarithms.
    for tag, q, absolute, relative in [('S7',5,844,170),('S5',4,785,145)]:
        data = json.loads((root.parent/'certificates'/'sign_profiles'/(tag+'.json')).read_text())
        arity,_,_,B,d,rho = map(Q,data['source'][1].split()[:6])
        r = int(data['r'])
        assert q == arity and r > 1 and 0 < rho < 1
        beta = B/(1+(B-1)*d)
        assert (beta**(q+1)/rho)**1000 > r**absolute
        assert (beta**(q-4)/rho)**1000 > r**relative
    h = Q('.897')
    assert h/7 > Q('.128') and 2*h/7 > Q('.256')
    for extra, target, end, mu in [(0,11,'12.264','8.265'),(1,10,'11.219','7.22'),(2,9,'10.219','6.22')]:
        decay = (Q(end)-extra)*h + sum([Q('.844'),Q('.785')][:extra])
        assert decay > target and Q(end)-4+Q('0.0000001') < Q(mu)
    for a,b,mu,decay,expected in [
            map(Q,('7.99','.14','8.265','.16703','6.995')),
            map(Q,('5.95','.62','7.22','.63360','6'))]:
        assert (h*a-7 if a>7 else Q('.128')*(a-1)) == decay > b
        service = max(6,3+mu/2)-b
        visible = max(6,3+a/2)
        counters = max(5,2+a-b-3,2+(a-b)/2)
        assert max(service,visible,counters)==expected
    a,b,c,d,m = map(Q,('4.74','1.01','3.74','.75','6.22'))
    for length, packet, bound in [(a,b,'1.01644'),(c,d,'.76044')]:
        assert Q('.315')+Q('.256')*(length-2)==Q(bound)>packet
    assert max(6,(5+m)/2,2+m/2,2+a-b,2+b)-b==Q('4.99')
    assert max(1+a,2+a/2,2+a-b,2+d,2+c-d)-d==Q('4.99')
    assert max(2+c-d,2+max(0,c-b),1+c,2+c/2)==Q('4.99')
    print('PASS: delayed archive exponents c7 6.995, S7 6, S5 5 including construction')
if __name__=="__main__":
    check()
    delayed()
