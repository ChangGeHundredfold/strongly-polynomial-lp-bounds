from pathlib import Path
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO
import sys
assert __debug__
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'certificates/related_work/cascade'))
with redirect_stdout(StringIO()):
    import priced as a
    v=a.v
    assert 1<=min(v.g)<=max(v.g)<=v.Z
    assert v.B==Q('5.812843901546') and v.d==Q('.066162613566')
    for i in range(79):
        for j in range(79):
            lo,hi,b,f=v.band(i,j)
            assert b*hi <= (v.B-v.beta/v.Z)/(v.B-1)
            assert 1<b<v.B
    book=a.prev.cbook
    keys=sorted(a.w.ks[:-1],reverse=True)
    with a.patch.object(book,'row',a.speed):
        tags,rows=book.plan(keys,True)
    assert a.certify(20)==Q('0.050738052515')
    assert a.certify(21)==Q('0.050762163655')
tags+=['S7','S5']
prices=[Q(book.pricing(t if isinstance(t,int) else book.arity(t))) for t in tags[:-2]]+[Q(6),Q(5)]
T=Q('28.70257390')
def grow(t):
    g=x=Q(0)
    for k,p in zip(tags,prices,strict=True):
        y=t-4-p-Q('0.0000002')
        assert y>x and p>=rows[k][0]+1
        g+=(y-x)*rows[k][1]
        x=y
    return g
assert grow(T)>1>grow(T-Q('0.00000001'))
def exact(q):
    v=int(q*10**12)
    if Q(v,10**12)!=q: return str(q)
    return f'{v//10**12}.{v%10**12:012d}'.rstrip('0').rstrip('.')
s=''
for k,p in zip(tags,prices,strict=True):
    s+=f'{k} & {exact(p)} & {exact(rows[k][1])} & {exact(T-4-p-Q("0.0000002"))}'+r'\\'+'\n'
print(s, grow(T)-1, grow(T-Q('0.00000001'))-1)
assert (root/'rows.tex').read_text().strip()==(s.replace('_',r'\_')).strip()
