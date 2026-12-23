"""Use simple T7 on the q=317 new block; record T317's repeated spectrum."""
from screen79 import projection,report
from krylov import *
q0=317
Y,cut=projection(q0)
assert Y.ncols()==g
A7=cut(mod(obtain(7),q0)); A317=cut(mod(obtain(317),q0)); A5=cut(mod(obtain(5),q0))
P7=report(7,A7,q0); P317=report(317,A317,q0); P5=report(5,A5,q0)
assert P7.gcd(P7.derivative()).degree()==0
factors=[(list(map(int,f.coeffs())),m) for f,m in P317.factor()[1]]
print('T317 factors (degree,multiplicity):',[(len(f)-1,m) for f,m in factors],flush=True)
assert A7*A317==A317*A7 and A7*A5==A5*A7
v=None
for seed in range(20):
    v=N([[((i*i+1+seed*(i+1))%q0)] for i in range(g)],q0)
    cols=[];w=v
    for i in range(g):
        cols.append(w.entries());w=A7*w
    K=N(cols,q0).transpose()
    rank=K.rank()
    print('cyclic seed',seed,'rank',rank,flush=True)
    if rank==g:break
assert rank==g
D=K.inv()
def coordinates(B):
    assert A7*B==B*A7
    r=D*(B*v)
    assert K*r==B*v
    R=P([int(x) for x in r.entries()],q0)
    z=N([[0] for _ in range(g)],q0)
    for i in reversed(range(R.degree()+1)):z=A7*z+int(R[i])*v
    assert z==B*v
    return list(map(int,R.coeffs()))
C5=coordinates(A5); C317=coordinates(A317)
result={
 'q':q0,'separator':7,'P7':list(map(int,P7.coeffs())),
 'T317':{'charpoly':list(map(int,P317.coeffs())),'disc_defect':P317.gcd(P317.derivative()).degree(),
         'det':int((-1)**g*P317(0)),'det_I_minus':int(P317(1)),
         'factors':[{'coefficients':f,'multiplicity':m} for f,m in factors]},
 'seed':seed,'coordinates':{'5':C5,'317':C317}}
(here/'centralizer317.json').write_text(json.dumps(result,separators=(',',':')))
(here/'P7_mod317.json').write_text(json.dumps(result['P7']))
print('centralizer coordinates verified: T5 and T317 in F_317[T7]',flush=True)
print('PASS',flush=True)
