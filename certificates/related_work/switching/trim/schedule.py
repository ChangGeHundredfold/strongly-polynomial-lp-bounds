"""Independent exact accounting. No optimizer, cached log rates only for the optional tail."""
from pathlib import Path
from fractions import Fraction as Q
import sys,json
here=Path(__file__).resolve().parent
root=here.parents[2]
sys.path.insert(0,str(here.parent/'soft_jump/audit2997'))
import budget as audit
if not __debug__:raise RuntimeError("enable assertions")
nu=Q('1e-7')
def down(x,d=12):
    return Q((x*10**d)//1,10**d)
def up(x,d=12):return -down(-x,d)
def show(x,d=12):
    a=x*10**d//1
    return f'{a//10**d}.{a%10**d:0{d}d}'
def arity(tag):
    if '_' in tag:return int(tag.split('_')[-1])
    return dict(t12=12,t10=10,c9=9,c7=7)[tag]
def head(tag,moment):
    t=json.loads((here/(tag.split('_')[0]+'.base')).read_text())
    q,n,r0,B,d,rho=map(Q,t['header'][:6])
    r=Q(json.loads((here/(tag+'.row')).read_text())['r']) if '_' in tag else r0
    x,y,h,hhi=audit.rate((q,r,B,d,rho))
    assert r<=r0 and r.denominator==1 and r%2==1
    if moment:
        # The same old moment matrix and potential apply. The numerator
        # only increases as r decreases. Leave this increase unused.
        assert r*rho/((B/(1+(B-1)*d))**7)>1
        x=Q(t["moment"])*audit.log_interval(r0)[0]/audit.log_interval(r)[1]
        assert x>y
    return int(q),down(x),down(h)
def tail(moment):
    if not moment:
        return {name:(int(row[0]),down(audit.rate(row)[0]),down(audit.rate(row)[2]))
                for name,row in audit.inputs() if name!='S12'}
    rows={}
    for line in (root/'round66_sign/cycles.log').read_text(encoding='utf-8-sig').splitlines():
        w=line.split()
        if w and w[0] in ('S7','S6','S5','W4'):rows[w[0]]=int(w[1]),Q(w[2]),Q(w[3])
    return rows
def pricing(k):
    assert 6<=k<=25
    metrics=[k,(k-4)+4,(k-2)+2,max(k-2,5)+1,(k-2)+1,7 if k>=7 else 6]
    for a in (1,2):
        i=(k-a)//2;j=k-a-i
        assert min(i,j)>=2
        metrics.append(a+max(i+j,i+1,j+1))
    assert max(metrics)==k
    return k
classic=['t12','t10','c9','c7']
order=['t12_22','t12_19','t12_16','t12_14','t12_12','t10_11','t10','c9','c7_8','c7']
dense=['t12_'+str(k) for k in range(25,11,-1)]+['t10_11','t10','c9','c7_8','c7']
def account(tags=dense,moment=False,target=None,verbose=False,long=False):
    rows={tag:head(tag,moment) for tag in tags}
    rows.update(tail(moment))
    H=rows[tags[0]][2]
    assert tags[-1]=='c7' and all(H>=rows[t][2] for t in tags)
    assert all(rows[a][1]>rows[b][1] for a,b in zip(tags,tags[1:]))
    C=[(t,Q(pricing(arity(t)))+2*nu) for t in tags]
    if long:
        loss=sum((H-rows[t][2])*(p-q) for (_,p),(t,q) in zip(C,C[1:]))
        C[-1]=('c7',up(3+((11+loss)/H-4+nu)/2+2*nu))
        C.append(('S7',7+2*nu))
    cost=sum((H-rows[t][2])*(p-q) for (_,p),(t,q) in zip(C,C[1:]))
    q5='S6' if long else 'S7'
    g=H-rows[q5][2]
    price=up((H+10+cost+C[-1][1]*g+3*nu*H)/(2*H+g))
    C.extend([(q5,price),('S5',6+2*nu),('W4',6+nu)])
    tailmass=sum((a-b)*rows[t][1] for (_,a),(t,b) in zip(C,C[1:]))
    critical=4+C[0][1]+(1-tailmass)/rows[tags[0]][1]
    T=Q(target) if target is not None else up(critical+Q('1e-20'),8)
    G=X=E=top=Q(0)
    if verbose:
        print('moment',moment,'long',long,'T',show(T,8),'threshold',show(critical,14))
        print('row  width  cumulative  v  h  mu  required  charge')
    for t,c in C:
        q,v,h=rows[t]
        x=T-4-c-X
        X+=x
        E+=x*max(H-h,0)
        mu=(q+5+E)/H-4
        top=max(top,mu+nu)
        high=t in tags
        slope=Q(3) if (high and (long or t!='c7')) or (long and t=='S7') else Q('2.5')
        base=pricing(arity(t)) if high else 7 if long and t=='S7' else 6
        need=max(slope+(mu+nu)/2,6,q+1,base)+(2 if high or (t=='S7' and long) else 1)*nu
        assert 0<x and need<=c and X+c+4==T and 4<=mu and mu+nu+4<13
        if t=='c7':assert X-x>13
        if verbose:print(t,*[show(i) for i in (x,X,v,h,mu,need,c)])
        G+=v*x
    extra={'setup':Q(24),'map':16+top,'static build':14+top,'static read':8+top+max(6,3+(6+top)/2),'labels':4+X+6,'learn':Q(6),'front':Q(9)}
    assert G==1+(T-critical)*rows[tags[0]][1] and G>1 and max(extra.values())<T
    if verbose:
        for key,u in extra.items():print(key,show(u))
        print('G-1',G-1,show(G-1,18),'T',T,'OK')
    return critical,G
def main():
    for moment in [False,True]:
        base=account(classic,moment)[0]
        assert up(base,8)==Q('29.48250401' if moment else '29.48614613')
        print('thresholds: moment',moment)
        for k in (12,14,16,19,22,25):
            sub=[tag for tag in dense if arity(tag)<=k]
            expr=account(sub,moment)[0]
            print('maximum k',k,'threshold',show(expr,12),'gain',show(base-expr,12))
        print('sparse threshold',show(account(order,moment)[0],14))
        account(moment=moment,verbose=True)
    print('long threshold',show(account(long=True)[0],14))
    small=[t for t in order if arity(t)<=16]
    print('sparse k<=16 at T=29.48, surplus',account(small,target='29.48')[1]-1)
    v=Q('0.0519')
    print('given the four exclusions, v <',show(v),'consequence 10+1/v',show(10+1/v),'19v',show(19*v))
if __name__=='__main__':main()
