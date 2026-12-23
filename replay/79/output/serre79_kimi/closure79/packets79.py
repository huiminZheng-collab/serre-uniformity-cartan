from pathlib import Path
from math import isqrt
from flint import nmod_poly
import json,os
if not __debug__:raise RuntimeError('enable assertions')
root=Path(__file__).resolve().parent;p,q=79,317
def save(f,x):
    t=root/(f+'.tmp');t.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(t,root/f)
def mul(x,y,m):
    a,b=x;c,d=y
    return (a*c+3*b*d)%m,(a*d+b*c)%m
def inv(x,m):
    a,b=x;v=pow(a*a-3*b*b,-1,m);return a*v%m,-b*v%m
def ev(co,x,m):
    a,b=0,0
    for c in reversed(co):a,b=mul((a,b),x,m);a=(a+c)%m
    return a,b
def root_data(D,g):
    H=json.loads((root/'support_packets.json').read_bytes())[str(D)]['class_polynomial']
    assert len(g)==3 and g[2]==1
    a=-g[1]*pow(2,-1,q)%q
    b=next(j for j in range(1,(q+1)//2) if (3*j*j-a*a+g[0])%q==0)
    x=a,b;assert ev(g,x,q)==(0,0)
    der=ev([i*c for i,c in enumerate(g)][1:],x,q);v,w=mul(ev(H,x,q*q),inv(der,q*q),q*q)
    lift=(a-v)%(q*q),(b-w)%(q*q)
    assert ev(H,lift,q*q)==(0,0) and tuple(i%q for i in lift)==x
    assert x not in ((0,0),(1728%q,0))
    k=mul(x,inv((a-1728,b),q),q);A=mul((-3,0),k,q);B=mul((-2,0),k,q)
    F=[0 if not i else 1 if pow(i,(q-1)//2,q)==1 else -1 for i in range(q)]
    def summand(i,j):
        y=mul((i,j),(i,j),q);r,s=mul((y[0]+A[0],y[1]+A[1]),(i,j),q)
        return F[((r+B[0])**2-3*(s+B[1])**2)%q]
    t2=-sum(summand(i,j) for i in range(q) for j in range(q))
    assert abs(t2)==2*q and pow(D%q,(q-1)//2,q)==q-1
    f2=t2//2%p;label_order=next(i for i in range(1,p) if pow(f2,i,p)==1)
    return dict(D=D,factor=g,j=list(x),lift=list(lift),trace=None,trace_square=t2,torsion_degree=2*label_order,inner=False,outer_per_j=(p-pow(D%p,(p-1)//2,p))//2)
def main():
    z=root_data(-48,[233,41,1]);assert z['outer_per_j']==39 and z['torsion_degree']==4
    save('packet48.json',z);print(z,flush=True);print('PASS quadratic class factor and model data',flush=True)
if __name__=='__main__':main()
