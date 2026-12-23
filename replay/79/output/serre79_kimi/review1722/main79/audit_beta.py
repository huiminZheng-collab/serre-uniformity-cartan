"""Alternative reduced pairing checks mod 317 with shared horizontal data. python -B audit_beta.py with python-flint."""
from pathlib import Path
from flint import nmod_mat as Mat, nmod_poly as Poly
import json,hashlib,functools,itertools,math
if not __debug__: raise ValueError("enable assertions")
here=Path(__file__).resolve().parent
root=here.parents[2]/'serre79_kimi'/'closure79'
p,q,g=79,317,228
hashes={}
def raw(f):
    b=(root/f).read_bytes()
    hashes[f]=hashlib.sha256(b).hexdigest()
    return b.decode('utf-8-sig')
def read(f):return json.loads(raw(f))
def mat(x):return Mat(x,q)
def col(x):return mat([x]).transpose()
def flat(x):return list(map(int,x.entries()))
def eye(n):return mat([[int(i==j) for j in range(n)] for i in range(n)])
def diag(l):return mat([[x if i==j else 0 for j in range(len(l))] for i,x in enumerate(l)])
def poly(a):return Poly(flat(a),q)
A2,A3,U=[mat(read('T%d.json'%i)) for i in (2,3,317)]
A=mat(read("T7.json")); P=A.charpoly(); I=eye(g)
assert P.degree()==g and P.gcd(P.derivative()).degree()==0
assert A2*A3==A3*A2 and A*U==U*A and (I-U).det()!=0
def orbit(x):
    r=mat([x]); rows=[]
    for i in range(g):
        rows.append(flat(r));r=r*A
    return mat(rows)
vs=read('sums.json')
K=orbit(vs['-16']); J=K.inv()
def coord(v):return poly(mat([v])*J)
def coeff(v):return [int(v[i]) for i in range(g)]
X=Poly([0,1],q)
def mult(z):
    rows=[]
    for _ in range(g):
        rows.append(coeff(z));z=z*X%P
    return mat(rows)
S=read('hecke_indices.json')
ns=S['ns']
assert len(ns)==len(set(ns))==280 and max(ns)<=300
C={int(n):Poly(x,q) for n,x in S['coordinates'].items()}
assert mult(C[2])*K==K*A2 and mult(C[3])*K==K*A3
assert mult(C[7])*K==K*A
# B(x,y)=[X^(g-1)] Lxy mod P in a common cyclic basis.
z=Poly([1],q); top=[]
for _ in range(2*g-1):
    top.append(int(z[g-1])); z=z*X%P
R=mat([top[i:i+g] for i in range(g)])
assert R.det()!=0
# Gauge fix: remove component 7 and solve for the other six coefficients.
ls=raw('brandt.out').splitlines()
E=diag(json.loads(next(s[2:] for s in ls if s.startswith('E='))))
B={i:mat(x) for i,x in [json.loads(s[7:]) for s in ls if s.startswith('BRANDT=')]}
B[1]=eye(7)
@functools.cache
def bn(n):
    if n in B:return B[n]
    r=next(k for k in range(2,n+1) if n%k==0)
    assert r<n
    return B[r]*bn(n//r)-(r*bn(n//(r*r)) if n%(r*r)==0 else 0*B[1])
t=E.inv()*col([1]*7)
M=12*t*t.transpose()-(p-1)*E.inv()
assert M.rank()==6 and not any(flat(M*col([1]*7)))
M0=mat([[int(M[i,j]) for j in range(6)] for i in range(6)])
fqt=(pow(p,q-1,q*q)-1)//q
def vert(z):
    v=M0.solve(-col(flat(z)[:6]))
    u=col(flat(v)+[0])
    assert M*u==-z
    return u.transpose()
V={-i:((q+1)*B[1]-B[q])*col(x) for i,x in [json.loads(s[3:]) for s in ls if s.startswith("CM=")]}
sol=[]; rowsout={}
for a,b in [(4,11),(4,67),(11,67)]:
    nm='%d_%d'%(a,b)
    hh={}
    for row in raw('h'+nm+'.out').splitlines():
        n,x,y,z,h=map(int,row.split())
        assert n not in hh and (x-2*y+z)%q==h
        hh[n]=h
    vv=vert(V[a])
    vertical=[int((vv*bn(n)*V[b])[0,0])*fqt%q for n in ns]
    assert all((vert(bn(n)*V[b])*V[a])[0,0]==(vv*bn(n)*V[b])[0,0] for n in ns)
    rhs=[(hh[n]+v)%q for n,v in zip(ns,vertical)]
    u=coord(vs[str(-a)])*coord(vs[str(-b)])%P
    F=mat([coeff(u*C[n]%P) for n in ns])*R
    fl=F.tolist()
    rr,rk=mat(list(reversed(fl))).transpose().rref()
    assert rk==g
    chosen=[len(ns)-1-next(j for j in range(len(ns)) if rr[i,j]) for i in range(g)]
    L=mat([fl[i] for i in chosen]).solve(col([rhs[i] for i in chosen]))
    assert F*L==col(rhs)
    sol.append(poly(L))
    rowsout[nm]={'held_out':[n for i,n in enumerate(ns) if i not in chosen],
                  'prior_heldout_in_training':sum(ns.index(n) in chosen for n in S['extra']),
                  'checks':len(ns),'mismatches':0}
    print(nm,rowsout[nm],flush=True)
assert sol[0]==sol[1]==sol[2]
G=mult(sol[0])*R
beta=J*G*J.transpose()

assert beta==beta.transpose() and all(H*beta==beta*H.transpose() for H in (A2,A3,A,U))
assert beta==mat(read('beta.json')) and int(beta.det())==176
print('PASS 51984 entries, det 176')
(here/'audit_beta.json').write_text(json.dumps(dict(reconstructions=rowsout,hashes=hashes,entries=g*g,shared_inputs='horizontal triples, Brandt table, logarithms, Hecke coordinates'),indent=2),encoding='ascii')
