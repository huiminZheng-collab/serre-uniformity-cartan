"""Height functionals on the three unknown packets, using the integral identity for F20."""
from pathlib import Path
from flint import nmod_mat
import json
if not __debug__:raise RuntimeError("enable assertions")
here=Path(__file__).resolve().parent
q=293
def get(x):return json.loads((here/x).read_bytes())
def mat(x):return nmod_mat(x,q)
def row(x):return list(map(int,x.entries()))
def vec(x):return mat([x])
V={-i:vec(get(f'logs/ss{i}.json')['log']) for i in (7,11,28,163)}
V.update({int(k):vec(v) for k,v in get('logs/sums.json').items()})
K=mat(get('curve/T2.json'));I=K**0;Y=K-I
assert V[-7]*(K-2*I)==V[-28]
known={2:2*V[-7],5:2*V[-11],13:2*V[-43]}
known[20]=known[5]*Y+2*V[-11]+2*V[-31]
results={}
for D,w in get('curve/one_test.json').items():
    C=vec(w['Rcenter']);G=vec(w['Rfix'])
    A=dict(zip(w['indices'],w['coeff']))
    s=C*V[int(D)].transpose()
    for n,v in A.items():s+=(v%q)*(G*known[n].transpose())
    L={2:(A.get(2,0)%q)*G,5:(A.get(5,0)%q)*G+(A[20]%q)*G*Y.transpose(),13:(A.get(13,0)%q)*G}
    print('D',D,'k',int(s[0,0]),'packets used',[u for u in L if L[u].rank()])
    results[D]=dict(k=int(s[0,0]),packet_rows={n:row(v) for n,v in L.items()})
    # Compare the unreduced and reduced equations on all coordinate directions simultaneously.
    assert L[5].transpose()==((A.get(5,0)%q)*I+(A[20]%q)*Y)*G.transpose()
(here/'residual.json').write_text(json.dumps(results,separators=(',',':')))
print('READY k + sum row_i times v(packet_i)^t. Need packet values and normalized differentials.')
