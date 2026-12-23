from axes55 import *
from points79 import points,lin,times,chosen,basis,p,q
from flint import nmod_mat,fq_default_ctx,fmpz_mod_poly_ctx
from forms79 import piv
import numpy as np
sys.path.insert(0,str(origin/'rational_outer79'))
import rational_outer79 as rr
from ordinary64 import geometric_field
from time import monotonic
D=-16
tt=-22
base=points(D,[23,1],tt)
K,R,j,delta,U,V,ep,e,r,ch=base
assert (e,r,K.degree())==(80,40,40) and int(j)==294
fr=pow(2*ch,-1,p),tt*pow(2,-1,p)%p
reps=[]; lookup={}
for u in range(p):
 for v in range(p):
    a=(u,v)
    if a==(0,0) or a in lookup:continue
    b=a
    for z in range(e):
        assert b not in lookup
        lookup[b]=(len(reps),z%r,1 if z<r else -1)
        b=times(fr,b)
    assert b==a
    reps.append(a)
z=j/(j-1728)
ctx=dict(fr=fr,symbolic=False,reps=reps,lookup=lookup,r=r,K=K,R=R,j=j,delta=delta,U=U,V=V,ep=ep,
  A=R([-3*z*delta**2]),B=R([-2*z*delta**3]),theta=K(3).sqrt(),functionals=np.array([[pow(12*294,-1,q)]]))
F=rr.frobenius_matrix(ctx)
assert tr(F)==tt%79 and det(F)==1
H=(0,1,3,0)
Js=set()
for a in range(p):
 for b in range(p):
    if (a*a-3*b*b)%p!=3:continue
    J=normJ((a,b,-3*b%p,-a%p))
    assert sq(J)==(3,0,0,3) and mm(J,H)==tuple(-i%p for i in mm(H,J))
    Js.add(J)
assert len(Js)==40
orbs=[]
while Js:
    J=min(Js);orb=[]
    while not orb or J!=orb[0]:
        Js.remove(J)
        orb.append(J)
        J=rr.conjugate_J(F,J)
    orbs.append(orb)
assert tuple(map(len,orbs))==(20,20)
core.note('F, orbits',F,[a[0] for a in orbs])
corr=delta**(-(q-1)//2)
def compress_setup():
    u=K.gen()+K.gen().frobenius(20)
    M=nmod_mat([flat(u**i) for i in range(20)],q)
    I=piv(M)
    assert len(I)==20
    Z=nmod_mat([[int(M[i,j]) for j in I] for i in range(20)],q)
    def compress(row):
        B=nmod_mat([flat(x) for x in row],q)
        X=nmod_mat([[int(B[i,j]) for j in I] for i in range(len(row))],q)*Z.inv()
        assert X*M==B
        return [list(map(int,r)) for r in X.tolist()]
    poly=[(-c)%q for c in compress([u**20])[0]]+[1]
    K20=fq_default_ctx(q,20,'z',modulus=fmpz_mod_poly_ctx(q)(poly),fq_type='FQ_NMOD')
    return K20,poly,compress
def geometry():
    K20,poly,compress=compress_setup()
    jets=rr.ordinary_axis_data(ctx)
    assert all(corr*jets[0][a].frobenius()==jets[0][times(fr,a)] for a in lookup)
    records=[];seen=set()
    for orb in orbs:
        opened=rr.ordinary_axis_open(ctx,jets,orb[0],294)
        raw,tan=opened['raw'],opened['tan']
        P=rr.normalize_field(raw)
        A=compress(P);B=compress(tan)
        for z in range(20):
            key=tuple(tuple(flat(K20(a).frobenius(z))) for a in A)
            assert key not in seen
            seen.add(key)
        assert geometric_field(K,P,tan,j,0)
        trtan=[int(K20(a).trace()) for a in B]
        records.append(dict(P=A,open_tan=B,tan=trtan,degree=20,orbit=orb))
        core.note('geometry',orb[0],trtan[:8])
    mat=nmod_mat([list(a) for entry in records for a in zip(*entry['P'])],317)
    assert mat.rank()==40
    (here/'O16_points.json').write_text(json.dumps(dict(D=-16,field_modulus=poly,records=records,F=F,rank=40)))
    core.note('PASS O-16 points')
if __name__=='__main__':geometry()
