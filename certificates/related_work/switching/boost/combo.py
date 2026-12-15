"""Account for 79-state charged rows at several auxiliary degrees. Direct and common order 8000."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from fine import *
import ledger as book
from schedule import down as floor12,show
if not __debug__:raise RuntimeError("enable assertions")
direct_head=book.head
direct_tail=book.tail
def param(path,log,tag):
    record=budget.raw(path)
    q0,r,b,d0,p=record
    w=log.read_text(encoding='utf-8-sig').splitlines()[-1].split()
    z=1+(b-1)*d0
    assert w[0:2]==['certified',tag] and w[6]=='L'
    assert list(map(Q,w[2:6]))==[r,b,z,r*p/(b/z)**7] and q0==6
    return (*record,Q(w[7]))
data={'tuned':param(src/'tuned.txt',src/'tuned.log','tuned')}
for name in ('c7','c9','t10'):
    a=root/'round68_pricing'
    data[name]=param(a/(name+'.txt'),a/('plain'+name+'.log'),name)
def rate(name,branch,moment):
    q0,r,b,d0,p,L0=data[name]
    assert 1<branch<=r and branch%2 and q0==6
    v,_,h,_=budget.rate((q0,Q(branch),b,d0,p))
    if moment:
        z=1+(b-1)*d0
        A=branch*p/(b/z)**7
        assert 1<A and 0<L0<2049
        logs=budget.log_interval
        extra=(logs(7999/L0)[0]/2-logs(A)[1])/8000
        v=(logs(b/z**2)[0]/2+extra)/logs(Q(branch))[1]
    return (6,floor12(v),floor12(h))
def new(k,moment):return rate('tuned',read(k)[0],moment)
def head(tag,moment):
    name=tag.split('_')[0]
    if tag==name:r=data[name][1]
    else:r=Q(json.loads((here.parent/'trim'/(tag+'.row')).read_text())['r'])
    assert direct_head(tag,False)==rate(name,r,False)
    return rate(name,r,moment)
def tail(moment):
    if not moment:return direct_tail(False)
    # Retrieve the certified same-parameter base terms, including the different W4.
    lines=(src/'joint70.log').read_text().splitlines()
    vals={a[-2]:Q(a[-1]) for a in map(str.split,lines) if a[:4]==['base','at','same','parameters']}
    z=direct_tail(True)
    ans={}
    for t in ('S7','S5','W4'):
        q0,v,h=z[t]
        assert 0<vals[t]<v
        ans[t]=(q0,floor12((5950*vals[t]+2050*v)/8000),h)
        line=[a for a in map(str.split,lines) if a and a[0]==t][-1]
        assert ans[t][1:]==tuple(map(Q,line[-2:]))
    return ans
def run(keys):
    assert keys[-1]==12 and keys==sorted(set(keys),reverse=True)
    assert len(set(tuple(read(k)[3]) for k in keys if k!=12))<=1
    with patch.multiple(book,price_row=new,head=head,tail=tail):
        for moment in (False,True):
            for top in sorted(keys):
                threshold,_=book.calc([k for k in keys if k<=top],moment)
                print('max k',top,'threshold',show(threshold,14))
            c,G=book.calc(keys,moment,True)
            print('trial threshold at T=29',show(33-c,14))
            if not moment:
                test=[k for k in keys if k<=24]
                crit=book.calc(test)[0]
                print('T=29 truncating at',test[0],'G lower',show(1-(crit-29)*new(test[0],False)[1],15))
                print('target for root 3.57',show(book.calc(keys,False,rootcost=Q('3.57'))[0],14))
                print('target for root 3.569',show(book.calc(keys,False,rootcost=Q('3.569'))[0],14))
                if keys[0]==23:
                    print('adding 25 under H=h1 threshold',show(book.calc([25]+keys)[0],14))
                    print('T=29.431 G-1',show(book.calc(keys,target='29.431')[1]-1,15))
                    print('trial 3.569, T=28.9991 G-1',show(book.calc(keys,target='28.9991',rootcost=Q('3.569'))[1]-1,15))
                    light=[15,14,12]
                    print('through 15, T=29.433 G-1',show(book.calc(light,target='29.433')[1]-1,15))
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [23,21,19,17,15,14,12])
