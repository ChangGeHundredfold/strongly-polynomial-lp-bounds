"""Rational computation of local charges, H3/H4, and the two access models."""
from reserve import *
from collections import Counter
assert __debug__ and v.N==79
A=T**7
coef=(Q('16.39')+Q('71.23')*A/(beta-A))/(Q('16.39')+Q('71.23')/(beta-1))
@lru_cache(None)
def tables():
    op=o=Q(0)
    for i in range(v.N):
        for j in range(v.N):
            b=beta*v.g[j]/v.g[i]
            v0=max(v.M[j]/v.T[k]/b**(6-k) for k in range(7))
            o=max(o,v0);op=max(op,v.F[i][j]*v0)
    assert op>=Q('16.39') and o<=Q('71.23')
    assert coef>=(op+o*A/(beta-A))/(op+o/(beta-1))>1
    rec=json.loads((folder/'marked.json').read_text())
    assert list(map(Q,rec['step']))==v.S and list(map(Q,rec['loss']))==v.L
    assert list(map(Q,rec['T']))==v.T and rec['cap']==109100
    c=[1+(1-v.T[i]/v.T[i+1])*(H-1) for i in range(5)]+[H]
    assert c==sorted(c) and c[0]==1
    assert list(map(Q,rec['C']))==[x**(6-i) for i,x in enumerate(c)]+[1]
    assert max(map(Q,rec['C']))<=w.scale
    assert len(rec['tab'])==49 and all(len(r)==v.N and min(r)>0 for r in rec['tab'])
    marked=[[Q(r[i],10**19) for r in rec['tab']] for i in range(v.N)]
    old=w.tables()
    comp=lambda r:[min(x,w.scale*y) for x,y in zip(marked[r],old[12][r],strict=True)]
    fixed=[comp(i) for i in range(v.N)]
    large={9:[row[47] for row in old[9]],12:[min(m[47],y[47]) for m,y in zip(marked,old[12])]}
    print('marked beats uniform',sum(x<w.scale*y for f,g in zip(marked,old[12]) for x,y in zip(f[:48],g[:48])),
          'of',48*v.N,'o',float(o),'op',float(op),'tail coefficient',float(coef))
    return fixed,large
def K(m,rate,tail):
    assert m>=0 and 0<rate<1<A<beta
    if tail:assert m>0
    z=coef*A**(-m)/(1-rate/A if tail else 1)-(coef-1)*beta**(-m)/(1-rate/beta if tail else 1)
    assert z>0 and z<=A*(beta-1)/(beta-A)*A**(-m)/(1-rate/A if tail else 1)
    return z
@lru_cache(None)
def rates(L,rate):
    fixed,large=tables()
    x=rate/beta
    single=[None]+[v.up((rate/v.rho)**k) for k in range(1,49)]
    d0={};main={};side={}
    for d in large:
        d0[d]=v.U*sum(rate**j for j in range(d+1))
        for k in range(19,50):
            mult=K(max(0,k-1-d-L),rate,k==49)
            main[d,k]=v.up(rate**k*mult/(v.rho**48*(1-beta**(d-46))))
            side[d,k]=v.up(72*x**(k-d)/(1-x if k==49 else 1))
    out=[];hits=Counter()
    for i,g in enumerate(v.g):
        fixedrow=[v.up(fixed[i][k-1]*single[k]) for k in range(1,49)]
        row=fixedrow[:18]
        f={d:v.up(1+d0[d]/g) for d in large}
        for k in range(19,50):
            opts=[(v.up(main[d,k]*large[d][i]+side[d,k]*f[d]),d) for d in large]
            if k<49:opts.append((fixedrow[k-1],0))
            val,j=min(opts)
            hits[j]+=1; row.append(val)
        out.append(row)
    assert sum(hits.values())==31*v.N
    return out
@lru_cache(None)
def rate(r,rho,L,mo):
    u,C=law(L,mo)
    log=v.budget.log_interval
    m=r*rho/beta**7
    assert m>1
    delta=(log(1/C)[0]/2-log(m)[1])/8000 if mo else Q(0)
    V=a.bk.fl((log(u*B/Z**2)[0]/2+delta)/log(Q(r))[1])
    slope=a.bk.fl(log(beta**7/rho)[0]/log(Q(r))[1])
    assert 0<V<slope<1
    return 6,V,slope
@lru_cache(None)
def read(k,L):
    if not L:
        assert k==12
        return w.read2(k)
    if L==-1:return w.read2(k)
    rec=json.loads((folder/'rows'/f'k{k}L{L}.json').read_text())
    assert (rec['k'],rec['L'],rec['tag'])==(k,L,'marked') and k in w.ks and L in [20,21,23]
    assert 7<=rec['r']<=109100 and type(rec['r'])==int and rec['r']%2
    assert v.rho<=Q(rec['rho'])<1 and list(map(Q,rec['exit']))==a.updated
    return rec
@lru_cache(None)
def option(k,mo):
    choices=[]
    if k==12:
        with patch.object(a.source,'read',w.updated):choices.append((a.base(12,mo),0))
    else:
        rec=read(k,-1)
        choices.append((rate(rec['r'],Q(rec['rho']),21,mo),-1))
    if '--baseline' not in sys.argv:
        for f in (folder/'rows').glob(f'k{k}L*.json'):
            L=int(f.stem.split('L')[-1])
            rec=read(k,L)
            choices.append((rate(rec['r'],Q(rec['rho']),L,mo),L))
    return max(choices)
def speed(k,mo):return option(k,mo)[0]
def verify():
    options={(k,option(k,mo)[1]) for mo in (False,True) for k in w.ks}
    paid={};sel={}
    for k,L in sorted(options):
        assert 0<=w.increase(k)<Q('.000042')
        rec=read(k,L)
        sel.setdefault(k,[]).append(rec)
        if L==0:continue
        r=rec['r'];rho=Q(rec['rho']);ex=tuple(map(Q,rec['exit']))
        if L<0:
            J,ell,P,mass=w.price(r,rho,ex)
        else:
            J0,ell=v.costs(r,ex,v.up,v.log_bounds)
            J=J0[0]
            assert min(J0)>0 and ell>0
            P=[v.up(m*(J+r*v.eta*Q('1e-8'))+Q('.002')+sum(c*y for c,y in zip(J0[1:],row,strict=True))) for m,row in zip(v.M,rates(L,rho),strict=True)]
            x=rho/beta
            mass=v.M[0]+72*x/(1-x)*(1+v.U*(sum(rho**j for j in range(L))+rho**L/(1-rho/A)))
        peak=Q(rec['c'][0])+r*v.M[0]*(v.bern(v.L,v.cap[0])-v.L[0])
        gap=peak/2-P[0]-2*mass*ell
        print('net entry',k,L,a.fmt(gap,8),'P0',a.fmt(P[0],6),flush=True)
        assert gap>1
        key=r,rho,ex
        if key in paid:assert paid[key]==(J,Q(0),P)
        paid[key]=J,Q(0),P
    def fees(r,rho,ex):
        if r==w.read2(12)['r']:return a.rp.fee(r,rho,ex)
        return paid[r,rho,tuple(ex)]
    while any(sel.values()):
        group={k:rows.pop() for k,rows in sel.items() if rows}
        with patch.multiple(v,R=w.profile(),read=lambda k:group[k],bonus=w.increase,tilted=fees):
            v.contracts(sorted(group))
def arr(keys,mo,verbose=False,bottom=Q(5),target=None):
    nu=Q(1,10**7)
    bk=a.bk
    with patch.object(bk,'row',speed):tags,rows=bk.plan(sorted(keys,reverse=True),mo)
    tags+=['S7','S5']
    def power(t):
        if t=='S5':return bottom
        if t=='S7':return Q(6)
        return Q(bk.pricing(t if type(t)==int else bk.arity(t)))
    P=[power(t)+2*nu for t in tags]
    V=[rows[t][1] for t in tags]
    assert all(x>y for x,y in zip(V,V[1:])) and 5<=bottom<6
    crit=4+P[0]+(1-sum((i-j)*r for i,j,r in zip(P,P[1:],V[1:])))/V[0]
    T0=target if target else bk.ceil(crit+Q('1e-18'),8)
    x=G=top=Q(0);hmin=Q(1)
    for i,t in enumerate(tags):
        q,y,h=rows[t];hmin=min(hmin,h)
        w0=T0-4-P[i]-x
        assert w0>0 and power(t)>=max(q+1,5) and 0<h<1
        mu=(q+5)/hmin-4
        assert 4<mu and mu+nu+4<13
        top=max(top,mu+nu)
        if t in ('S7','S5'):assert x>13
        G+=w0*y
        x+=w0
        if verbose:print('row',t,'width',a.fmt(w0),'X',a.fmt(x),'V',a.fmt(y),'mu',a.fmt(mu),'cost',a.fmt(P[i]))
    extra=[24,26,16+top,14+top,8+top+max(6,3+(6+top)/2),4+x+5,7,9]
    assert max(extra)<T0 and G>1 and G==1+(T0-crit)*V[0]
    if verbose:
        print('extras',*[a.fmt(Q(z)) for z in extra])
        print('if p=3.28, T',a.fmt(T0-Q('.72'),8),'p threshold for 28',a.fmt(32-crit,14))
        assert max(extra[:5])<T0-Q('.72')
        print('largest bottom fee to reach 29',a.fmt(bottom+(29-crit)*V[0]/V[-1],14))
        assert tags[0]==24 and tags[1]==23
        D=crit-28
        topwidth=crit-4-P[0]
        assert 0<topwidth<1
        gap=topwidth*V[0]+(D-topwidth)*V[1]
        print('at 28, k23 width',a.fmt(1-(D-topwidth)),'deficit at 28',a.fmt(gap,14),'at 29 surplus',a.fmt((29-crit)*V[0],14))
        for b0 in [Q(4),Q('3.75'),Q('3.5')]:
            print('if extra bottom to',b0,'required rate',a.fmt(gap/(5-b0),14))
    print('ARRAY',mo,len(keys),'bottom',bottom,'T',a.fmt(T0,8),'critical',a.fmt(crit,14),'G-1',a.fmt(G-1,16))
    return crit,T0,G
def ledger():
    for mo in (False,True):
        for k in w.ks:
            s,L=option(k,mo);rec=read(k,L)
            print('choice',mo,k,'L',L,'r',rec['r'],'V',a.fmt(s[1]))
        with patch.object(a,'row',speed):
            c,t,g=a.plan(w.ks,mo,detail=True)
        print('SEQ',mo,'T',a.fmt(t,8),'G-1',a.fmt(g-1,16))
        for subset in [[12],[12,15],[12,15,20],w.ks[:-1]]:
            arr(subset,mo,verbose=len(subset)>3)
        arr(w.ks[:-1],mo,bottom=Q('5.4'))
        arr(w.ks[:-1],mo,target=Q('28.71'))
if __name__=='__main__':
    if '--ledger' not in sys.argv:verify()
    ledger()
