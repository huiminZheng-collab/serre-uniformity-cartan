from pathlib import Path
import json
import numpy as np
from flint import fq_default_ctx
from collections import Counter
from hashlib import sha256
p,q=79,317
HERE=Path(__file__).resolve().parent
KDIR=HERE.parents[1]/'serre79_kimi'
TD=KDIR/'third_kind79'
QD=KDIR/'closure79'
K=fq_default_ctx(q,40,'s',fq_type='FQ_NMOD')
T=np.array(json.loads((QD/'T317.json').read_bytes()),dtype=np.int64)
def read(i):return {tuple(r['J']):r for r in json.loads((TD/f'ordinary64_env{i}.json').read_bytes())['records']}
R0,R1=read(0),read(1)
t=150
ch=next(c for c in range(1,p) if (c*c*(t*t-4)-3)%p==0)
s=pow(2*ch,-1,p)
b=t*pow(2,-1,p)%p
F=np.array([[b,s],[3*s%p,b]],dtype=np.int64)
G=np.array([[b,-s],[-3*s,b]],dtype=np.int64)%p
assert np.array_equal(F@G%p,np.eye(2,dtype=np.int64))
def action(J):
    U=F@np.array(J,dtype=np.int64).reshape(2,2)@G%p
    return min(tuple(map(int,U.ravel())),tuple(map(int,(-U%p).ravel())))
def partition():
    left=set(R0)
    while left:
        J=min(left)
        orb=[]
        while J in left:
            orb.append(J)
            left.remove(J)
            J=action(J)
        assert J==orb[0],(orb[0],J)
        yield orb
orbs=list(partition())
print('F_rel=',F,'ch',ch,'orbits',list(map(len,orbs)),flush=True)
def fl(raw):return [K(v) for v in raw]
def test():
    assert set(R0)==set(R1) and len(R0)==40
    lens={}
    for name in ['P','open_tan','raw']:
        a={j:fl(R0[j][name]) for j in R0}; b={j:fl(R1[j][name]) for j in R1}
        print('part',name,'shape',len(a),len(a[min(a)]),'pivot',set(r['pivot'] for r in R0.values()))
        ones=sum(x.frobenius()==y for j in a for x,y in zip(a[j],b[j],strict=True))
        twos=sum(x.frobenius()==y for j in a for x,y in zip(b[j],a[action(j)],strict=True))
        print('conjugation',ones,twos,flush=True)
        print('F2 fixes',sum(x.frobenius(2)==x for j in a for x in a[j]),'/',sum(map(len,a.values())))
        print('F40 fixes all first',all(x.frobenius(40)==x for x in a[min(a)]))
        lens[name]=[ones,twos]
        if name=='open_tan':
            for orb in orbs:
                traced=[sum((r[j][i] for j in orb for r in (a,b)),K.zero()) for i in range(228)]
                assert all(x.frobenius()==x for x in traced)
                tan_sum=np.array(list(map(int,traced)))
                print('orbit trace',tan_sum[:6], 'predicted Cartier', (tan_sum@T%q)[:6])
                for key in ['tan','cartier']:
                    x=np.sum([np.array(r[j][key]) for j in orb for r in (R0,R1)],axis=0)%q
                    exp=tan_sum if key=='tan' else tan_sum@T%q
                    print('cached',key,x[:4].tolist(), 'matches expected', int(sum(x[:,0]==exp)), 'rank', np.linalg.matrix_rank(np.stack([x[:,0],exp])))
    print('counts',lens)
if __name__=='__main__':test()

