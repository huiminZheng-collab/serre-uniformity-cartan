"""Reconstruct the two good-prime Hecke operators over Q, independently of the mod-q screen."""
from ambient import rows,Qpoly
from krylov import *
data=json.loads((here/'integral73.json').read_bytes())
C=Poly(data['P'])
F=obtain(0); A=obtain(5)
u=(F+I(d))*Z([[i*i+1] for i in range(d)])
v=u
H=aux(7)
for i in reversed(range(H.degree())):v=obtain(7)*v+H[i]*u
cols=[]; w=v
for i in range(g):cols.append(w.entries()); w=A*w
K=Z(cols).transpose()
assert K*Z([[-int(C[i])] for i in range(g)])==w
J=piv(mod(K,q).transpose())
assert len(J)==g
G=[293,439]
Y=Z([(obtain(t)*v).entries() for t in G]).transpose()
R=rows(K,J).solve(rows(Y,J))
assert Q(K)*R==Q(Y)
result={}
for t,L in zip(G,R.transpose().tolist()):
    U=obtain(t)
    assert U*A==A*U and U*F==F*U
    D=(Qpoly(L)*Qpoly(C.derivative()))%Qpoly(C)
    assert D.denom()==1
    B=D.numer()
    tr=int(B[g-1])
    assert tr==t+1-len((here.parent/f'table{t}.txt').read_text().splitlines())
    x=P(list(map(int,C.coeffs())),t)
    z=P([int(b)%t for b in B.coeffs()],t)
    c=x.derivative()
    assert int(x.resultant(c))!=0
    gcd1,s0,s1=c.xgcd(x)
    assert gcd1==1 and c*s0+s1*x==1
    y=(z*s0)%x
    a=int(x.resultant(y))
    b=int(x.resultant(1-y))
    assert (tr,a,b)=={293:(-178,71,195),439:(-344,0,1)}[t]
    print(t,'trace',tr,'det',a,'det I-T',b,'nullity',x.gcd(y).degree(),flush=True)
    result[t]=dict(numerator=list(map(int,B.coeffs())),reduced=list(map(int,y.coeffs())),trace=tr,det=a,detIminus=b)
(here/'aux73.json').write_text(json.dumps(result))
print('PASS')
