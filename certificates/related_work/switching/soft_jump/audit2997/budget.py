"""Independent direct-expansion certificate. All comparisons are rational."""
from pathlib import Path
from fractions import Fraction as F

here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__: raise RuntimeError("assertions required")
def log_small(y):
    assert 1<=y<=2
    t=(y-1)/(y+1)
    n=28
    lo=2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
    return lo,lo+2*t**(2*n+1)/((2*n+1)*(1-t*t))
def log_interval(x):
    assert x>=1
    k=0
    while x>=2:
        x/=2
        k+=1
    return tuple(a+k*b for a,b in zip(log_small(x),log_small(F(2))))
def floor10(x):
    return F(x*10**11//1,10**11)
def dec(x,n=12):
    z=x*10**n//1
    return f"{z//10**n}.{z%10**n:0{n}d}"
def raw(path):
    q,_,r,B,d,rho=map(F,path.read_text().splitlines()[1].split()[:6])
    return q,r,B,d,rho
def inputs():
    tab=root/'related_work/switching'
    yield 'S12',raw(here/'head.txt')
    yield 'S7',raw(root/'round56_core/fast7.txt')
    for name,p,r in [('S6',tab/'assignment/signed6.txt',12665),
                     ('S5',tab/'companion/signed5.txt',7285)]:
        q,_,B,d,rho=raw(p)
        yield name,(q,F(r),B,d,rho)
    path=root/'related_work/linear-programming-bounds-main/certificates/transport/envelopes/rows'
    a=path.read_text().splitlines()[2].split()
    yield 'W4',tuple(F(a[i]) for i in (0,2,4,5,6))
def rate(rec):
    q,r,B,d,rho=rec
    assert q in (4,5,6) and r>1 and r.denominator==1 and r%2==1
    assert 0<rho<1 and B>1 and 0<d<1
    Z=1+(B-1)*d
    assert B>Z**2
    u,v=log_interval(B/Z**2)
    t,w=log_interval((B/Z)**(int(q)+1)/rho)
    a,b=log_interval(r)
    return u/(2*b),v/(2*a),t/b,w/a

def run():
    T,nu=F('29.97'),F('.0000001')
    C=list(map(F,['7.14518','7','6.12612','6.0000002','6.0000001']))
    rates=[]
    for (name,row),q0,r0 in zip(inputs(),[6,5,5,4,4],[107311,14129,12665,7285,6519],strict=True):
        q,r,_,_,_=row
        assert (q,r)==(q0,r0)
        vl,vu,hl,hu=rate(row)
        v,h=floor10(vl),floor10(hl)
        assert 0<v<vl<=vu<v+F('1e-11') and v<h<hl<=hu<h+F('1e-11')<1
        rates.append((name,q,v,h))
        print(name,"r",r,"v >=",dec(v,11),"h >=",dec(h,11))
    # Upper bound on G for the *original* widths with the old head, using
    # the direct leaf argument alone, even granting the old moment rates
    # to the other rows. This is a control, not a lower bound on algorithms.
    orig=raw(root/'round66_sign/first.txt')
    assert orig[1]==107315
    widths=list(map(F,['18.82','.15','.8737617817','.1262380183','.0000001']))
    tail=list(map(F,['.045918774853','.041154212189','.035193872186','.029478164940']))
    direct=sum(x*y for x,y in zip(widths,[rate(orig)[1],*tail]))
    print("old widths, direct first plus previously credited tail",dec(direct))
    direct_all=sum(x*rate(t)[1] for x,t in zip(widths,[orig,*[p for _,p in list(inputs())[1:]]]))
    assert direct_all<1
    print("old widths with elementary rows, G upper <",dec(direct_all+F('1e-12')))
    H=rates[0][3]
    X=E=G=F(0)
    mus=[]
    print("row width cumulative cost required mu T")
    for i,((name,q,v,h),c) in enumerate(zip(rates,C,strict=True)):
        x=T-4-X-c
        assert x>0
        X+=x
        E+=x*max(0,H-h)
        mu=(q+5+E)/H-4
        mus.append(mu)
        assert 4<=mu and mu+4<13<T-4-C[0]
        if i==0:
            need=max(F(7),3+(mu+nu)/2)+2*nu
        elif i==1:
            need=max(F(7),q+2,3+mu/2)
        else:
            need=max(F(6),q+1,F('2.5')+(mu+nu)/2)+nu
        assert need<=c and 4+X+c==T
        G+=v*x
        print(name,*[dec(y) for y in (x,X,c,need,mu,T)])
    m=mus[0]+nu
    assert max(mus)==mus[0]
    items={'setup':F(24),'mapping':16+m,'static build':14+m,
           'static read':8+m+max(6,3+(6+m)/2),
           'labels':4+X+6,'learn':F(6),'front extra':F(9)}
    for name,item in items.items():
        print(name,dec(item))
        assert item<T
    print("G",G,"margin",G-1,"T",T)
    assert G>F("1.0000016") and T<30
    print("direct leaf and history budgets passed")
if __name__=="__main__":run()
