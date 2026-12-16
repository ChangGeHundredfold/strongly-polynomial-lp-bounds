"""Exact exponents for the sequential history construction in Appendix E."""
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal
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
    for i, row in enumerate((root/'rows.tex').read_text().splitlines()):
        tag, k, _, x = row.rstrip("\\").split(" & ")
        x, k = Q(x), Q(k)
        budget = k+Q("0.0000002")
        assert x+budget+4 == Q("28.70257390")
        live = max(Q("14.265"),x+4) if x<=Q("12.264") else x
        cost = max(Q(6),3+live/2)
        revised = cost if x <= cutoff else max(Q(6),3+cap/2)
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
if __name__=="__main__":
    check()
