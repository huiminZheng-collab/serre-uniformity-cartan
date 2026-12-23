"""CM endomorphisms and their level-73 matrices via the invariant differential equation at infinity."""
from pathlib import Path
import re,json
from collections import Counter
if not __debug__:raise RuntimeError('require assertions')
q=293
p=73
o=(0,0);e=(1,0)
def add(a,b):return ((a[0]+b[0])%q,(a[1]+b[1])%q)
def scale(k,v):return (v[0]*k%q,v[1]*k%q)
def neg(a):return scale(-1,a)
def sub(a,b):return add(a,neg(b))
def mul(a,b):return ((a[0]*b[0]+2*a[1]*b[1])%q,(a[0]*b[1]+a[1]*b[0])%q)
def inv(a):return scale(pow(a[0]*a[0]-2*a[1]*a[1],-1,q),(a[0],-a[1]))
def div(a,b):return mul(a,inv(b))
def times(*L):
    v=e
    for z in L:v=mul(v,z)
    return v
def plus(*L):
    v=o
    for z in L:v=add(v,z)
    return v
def prod(*L):
    v=[e]
    for a in L:
        w=[o]*(len(v)+len(a)-1)
        for i,t in enumerate(v):
            for j,s in enumerate(a):w[i+j]=add(w[i+j],mul(t,s))
        v=w
    return v
def dot(*L):
    z=[o]*max(map(len,L))
    for v in L:
        for k,t in enumerate(v):z[k]=add(z[k],t)
    return z
def der(v):return [scale(i,x) for i,x in enumerate(v) if i>0]
def at(v,x):
    a=o
    for z in reversed(v):a=add(mul(a,x),z)
    return a
def gauss(matrix):
    for i in range(len(matrix)):
        j=next(k for k,row in enumerate(matrix) if k>=i and row[i]!=o)
        matrix[i],matrix[j]=matrix[j],matrix[i]
        t=inv(matrix[i][i])
        matrix[i]=[mul(t,a) for a in matrix[i]]
        for j in range(len(matrix)):
            if i!=j:
                b=matrix[j][i]
                matrix[j]=[sub(x,mul(b,y)) for x,y in zip(matrix[j],matrix[i])]
    return [row[-1] for row in matrix]
def reconstruct(D,A,B):
    t=D%2;n=(t*t-D)//4
    u=(t*pow(2,-1,q)%q,next(x for x in range(q) if (8*x*x-D)%q==0))
    assert plus(mul(u,u),scale(-t,u),scale(n,e))==o
    h2=mul(u,u)
    h4=mul(h2,h2)
    h6=mul(h2,h4)
    g=[e]
    for k in range(1,2*n):
        r=[scale(1-i,a) for i,a in enumerate(g)]
        z=dot(prod(r,r,[e,o,A,B]),prod([neg(e)],g,g,g),prod([o,o,neg(mul(A,h4))],g),[o,o,o,neg(mul(B,h6))])
        g.append(scale(pow(2*k+1,-1,q),z[k]))
    den=[e]+gauss([[g[k-i] for i in range(1,n)]+[neg(g[k])] for k in range(n+1,2*n)])
    num=prod(g,den)
    assert all(x==o for x in num[n+1:2*n])
    P=prod([inv(h2)],num[:n+1][::-1]);Q=den[::-1]
    T=dot(prod(der(P),Q),prod([neg(e)],P,der(Q)))
    a=prod([B,A,o,e],T,T)
    b=prod([h2],Q,dot(prod(P,P,P),prod([A],P,Q,Q),prod([B],Q,Q,Q)))
    assert a==b
    def phi(point):
        x,y=point
        v=inv(at(Q,x))
        return mul(at(P,x),v),times(y,at(T,x),v,v,inv(u))
    return n,t,u,phi
def pointadd(P,Q,A):
    if not P:return Q
    if not Q:return P
    x,y=P;z,w=Q
    if x==z:
        if y==neg(w):return None
        s=div(add(scale(3,mul(x,x)),A),scale(2,y))
    else:s=div(sub(y,w),sub(x,z))
    r=sub(sub(mul(s,s),x),z)
    return r,sub(mul(s,sub(x,r)),y)
def mm(U,V):
    a,b,c,d=U;h,k,l,m=V
    return tuple(x%p for x in (a*h+b*l,a*k+b*m,c*h+d*l,c*k+d*m))
def minus(U):return tuple(-x%p for x in U)
def coord(s):
    x,y=map(int,s.split(','))
    return x,y
def point(s):return tuple(map(coord,s.split('/')))
identity=(1,0,0,1)
pack=json.loads(Path('../source/level73/serre73_wave2/divisors/packets.json').read_text())
def check(line):
    D,j,P,Q=line.split()[:4]
    j=coord(j[2:]);D=int(D[2:]);P,Q=point(P[2:]),point(Q[2:])
    rec,=[r for r in pack[str(D)] if r['j'][0]==j[0]]
    delta=(0,1) if rec['trace_square']<0 else e
    k=div(j,sub(j,(1728%q,0)))
    A=scale(-3,times(k,delta,delta))
    B=scale(-2,times(k,delta,delta,delta))
    for x,y in (P,Q):assert mul(y,y)==plus(times(x,x,x),mul(x,A),B)
    n,t,u,phi=reconstruct(D,A,B)
    table={}
    X=None
    for i in range(p):
        Y=X
        for h in range(p):
            table[Y]=(i,h)
            Y=pointadd(Y,Q,A)
        assert Y==X
        X=pointadd(X,P,A)
    assert X is None and len(table)==p*p
    a,c=table[phi(P)]
    b,d=table[phi(Q)]
    assert (a+d-t)%p==0 and (a*d-b*c-n)%p==0
    H=((2*a-t)%p,2*b%p,2*c%p,(2*d-t)%p)
    assert mm(H,H)==(D%p,0,0,D%p)
    expected={}
    for a in range(p):
        for b in range(1,37):
            J=(a,b,(5-a*a)*pow(b,-1,p)%p,-a%p)
            if mm(J,H)==mm(H,J):expected[J]='Y'
            elif mm(J,H)==minus(mm(H,J)) and D in (-8,-20,-52,-80):expected[J]='O'
    matched={tuple([int(a),int(b),int(c),-int(a)%p]):int(i) for i,a,b,c in re.findall(r'\[(\d+)=(\d+),(\d+),(\d+)\]',line)}
    assert expected.keys()==matched.keys()
    assert all(expected[J]=='Y' for J,i in matched.items() if i==0 and D!=-8)
    print('D',D,'j',j,'n',n,'kappa',u,'H',H,'marked',dict(Counter(expected.values())))
    if D==-8:
        # Rational j with 36 geometric marks and no rational marked point
        rows=json.loads(Path('../source/level73/serre73_wave3/packet25/log8.json').read_text())['rows']
        for key in ['tan','log']:
            V={tuple(tuple(a) for a in r[key]) for r in rows}
            assert len(V)==36
            assert all(any(y for x,y in row) and tuple((x,-y%q) for x,y in row) in V for row in V)
    return len(expected)*(1+bool(j[1]))
if __name__=='__main__':
    v=sum(check(line) for line in Path('jets.log').read_text().splitlines() if line.startswith('D='))
    assert v==349
    print('PASS',v,'geometric supersingular marks including conjugates')
