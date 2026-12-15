from fractions import Fraction as Q
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'round72_pricing'))
import audit as ref
from audit import a,v,w,option,read,law,beta,B,Z
if __name__=='__main__':
    for k in [24,15,12]:
        row,L=option(k,True)
        r=read(k,L)
        m=float(r['r']*Q(r['rho'])/beta**7)
        print(k,L,list(map(float,row)),m,r['r'],float(Q(r['rho'])))
    print([(k,float(u[-1])) for k,u in a.bk.cb.data.items()])
    print([(float(v.g[i]),float(sum(v.band(i,j)[3]*(1-v.band(i,j)[0])/(B-1) for j in range(v.N)))) for i in (0,1,10,50,78)])
