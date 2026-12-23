"""Verify all 80 marked projective points, compact them into 4 representatives in degree 20."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
from check import *
from flint import nmod_mat, fmpz_mod_poly_ctx
from array import array
import sys
if not __debug__:raise RuntimeError("enable assertions")
sys.path[:0]=[str(QD),str(TD),str(KDIR/'rational_outer79')]
from forms79 import po,piv
import scale79
def get(b,L):
    f=QD/f'cusp{b}.bin'
    words=array('H')
    with f.open('rb') as fp:words.fromfile(fp,f.stat().st_size//2)
    vl=len(words)//266
    assert vl*266==len(words) and vl>=L
    return [po(list(words[i*vl:i*vl+L])) for i in range(266)]
scale79.get=get
from ordinary64 import geometric_field
H=json.loads((HERE/'O64_trace_candidate.json').read_bytes())
for path,digest in H['sha256'].items():
    assert sha256((KDIR/path).read_bytes()).hexdigest()==digest
def plen(x):return list(map(int,x.to_list()))
u=K.gen()+K.gen().frobenius(20)
assert u.frobenius(20)==u
M=nmod_mat([plen(u**i) for i in range(20)],q)
I=piv(M)
assert len(I)==20
Z=nmod_mat([[int(M[i,j]) for j in I] for i in range(20)],q)
def compress(row):
    B=nmod_mat([plen(x) for x in row],q)
    X=nmod_mat([[int(B[i,j]) for j in I] for i in range(len(row))],q)*Z.inv()
    assert X*M==B
    return [list(map(int,r)) for r in X.tolist()]
poly=[(-c)%q for c in compress([u**20])[0]]+[1]
K20=fq_default_ctx(q,20,'z',modulus=fmpz_mod_poly_ctx(q)(poly),fq_type='FQ_NMOD')
H['field_modulus']=poly
H['gen_in_F317_40']=plen(u)
theta=K(3).sqrt()
j0=K(35)+108*theta
pseen=set()
for orb,entry in zip(orbs,H['records'],strict=True):
    assert len(orb)==10 and list(map(list,orb))==entry['Frob2_orbit']
    x=fl(R0[orb[0]]['P'])
    y=fl(R0[orb[0]]['open_tan'])
    assert x[0]==K.one()
    assert geometric_field(K,x,y,j0,0)
    A=compress(x);B=compress(y)
    entry['P']=A
    entry['open_tan']=B
    entry['scale_pass']=True
    compact=[K20(a) for a in A]
    assert len({tuple(tuple(plen(z.frobenius(i))) for z in compact) for i in range(20)})==20
    for r0 in orb:
        for env in (R0,R1):
            assert env[r0]['P']==list(map(plen,x))
            assert env[r0]['open_tan']==list(map(plen,y))
            pseen.add(tuple(map(tuple,env[r0]['P'])))
            x=[z.frobenius() for z in x]
            y=[z.frobenius() for z in y]
    assert [int(z.trace())*pow(2,-1,q)%q for z in y]==entry['tan']
    assert [int(K20(z).trace()) for z in B]==entry['tan']
    assert (np.array(entry['tan'])@T%q).tolist()==entry['cartier']
    print('PASS degree-20 component',orb[0],'geometry, full Frobenius, tangent, Cartier of traced vector',flush=True)
assert len(pseen)==80
assert np.array_equal(np.sum([a['log'] for a in H['records']],axis=0)%q,H['v'])
H.update(complete=True,scale_all=True,cartier_all=True,cartier_scope='Traced Cartier for each of four orbits, not 80 separate identities',coordinate_format='Power basis of F317[X]/field_modulus, ascending powers, degree 20.')
for filename in ['powers.json','j0.json']:
    H['sha256']['closure79/'+filename]=sha256((QD/filename).read_bytes()).hexdigest()
(HERE/'O64_certificate.json').write_text(json.dumps(H,separators=(',',':')),encoding='utf8')
print('PASS 80 distinct geometric points, 4 closed points of degree 20; total trace',H['v'][:12])

