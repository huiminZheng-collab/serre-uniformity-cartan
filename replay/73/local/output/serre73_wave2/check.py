"""Check the saved outputs. Run the component scripts separately to recreate inputs."""
from pathlib import Path
import json
from flint import nmod_mat as Mat,nmod_poly as Poly
if not __debug__: raise RuntimeError("enable assertions")
here=Path(__file__).resolve().parent
def read(f):return json.loads((here/f).read_bytes())
q=293;g=193
def mat(x):return Mat(x,q)
def row(x):return list(map(int,x.entries()))
def dot(a,b):return sum(x*y for x,y in zip(a,b))%q
S=read('../serre73_wave1/rank/span73.json')['T']
C=read('curve/one_test.json')
B=mat(read('height/beta.json'))
assert B==B.transpose() and B.ncols()==g and int(B.det())==263
K=mat(read('curve/T293.json'));T=mat(read('curve/T5.json'));I=T**0
assert K*T==T*K and int(K.det())==71 and int((I-K).det())==195
P=T.charpoly()
assert P.degree()==g and P.gcd(P.derivative())==1
assert (Poly(S['20'],q)-Poly(S['5'],q)-Poly(S['5'],q)*(Poly(S['2'],q)**2-3))%P==0
assert set(C)=={'-7','-11','-28','-43','-163'}
T2=mat(read('curve/T2.json'))
assert mat([read('logs/ss7.json')['log']])*(T2-2*I)==mat([read('logs/ss28.json')['log']])
print('PASS all 193 entries of v(-7)(T2-2)=v(-28)')
for D,H in C.items():
    t=read('curve/tangents.json')[D]
    e=mat([t['tangent']])
    c=read('logs/logs/-43_61.json') if D=='-43' else read('logs/ss'+D[1:]+'.json')
    assert c['j']==t['j']
    if D!='-43':
        assert c['tangent']==t['tangent'] and len(c['weights'])==294 and c['weights'][-1]
    assert H['Q']==t['Q'] and H['indices']==t['indices']
    assert sum(a*b for a,b in zip(H['coeff'],H['trace']))==0 and dot(H['coeff'],H['Q'])==0
    # Compute eZ by Horner, with the full recurrence for the cyclic 20 correspondence.
    op=Poly([],q)
    for u,n in zip(H['coeff'],H['indices']):
        op+=u*(Poly(S[str(n)],q)-(Poly(S['5'],q) if n==20 else 0))
    def evalrow(v):
        A=mat([[0]*g])
        for i in range(op.degree(),-1,-1):A=A*T+int(op[i])*v
        return A
    assert int((e*B*evalrow(e).transpose())[0,0])==0
    assert mat([H['Rfix']])*(I-K).transpose()==e*B
    assert -2*evalrow(mat([c['log']]))*mat([H['Rfix']]).transpose()==mat([[dot(H['Rcenter'],c['log'])]])
    print('D',D,'known center term in H',dot(H['Rcenter'],c['log']))
print('PASS five center contractions; fixed divisors and third-kind terms outstanding')
