"""Exact determinants and closed-point checks."""
from pathlib import Path
import numpy as np,json,re
from collections import defaultdict
if not __debug__:raise RuntimeError('assertions required')
q,g=293,193
root=Path('../source/level73')
b=root/'serre73_wave2';c=b/'curve';e=root/'serre73_wave3'
def read(f):return json.loads(f.read_text())
def arr(x):return np.asarray(x,dtype=np.int64)
I=np.eye(g,dtype=np.int64)
T,H,U=(arr(read(c/f'T{l}.json')) for l in [5,q,2])
def det(A):
    a=A%q;v=1
    for i in range(a.shape[0]):
        P=np.flatnonzero(a[i:,i])
        if not P.size:return 0
        k=i+int(P[0])
        if i!=k:a[[i,k]]=a[[k,i]];v=-v
        t=int(a[i,i]);v=v*t%q
        a[i+1:]=(a[i+1:]-a[i+1:,i,None]*((a[i]*pow(t,-1,q))%q))%q
    return v
def orb(v):
    A=np.empty((g,g),dtype=np.int64)
    for i in range(g):A[i]=v;v=v@T%q
    return A
assert np.array_equal(T@H%q,H@T%q)
print('det T293, I-T293',det(H),det(I-H))
assert (det(H),det(I-H))==(71,195)
V=defaultdict(lambda:np.zeros(g,dtype=np.int64))
a=[]
tangents=set()
def addt(u,v):
    z=tuple(zip(map(int,u),map(int,v)))
    assert z not in tangents
    tangents.add(z)
for line in Path('ordinary.log').read_text().splitlines():
    D,j=map(int,re.match(r'D=(-?\d+) j=(\d+)',line).groups())
    v=arr(list(map(int,line.split(' PASS log ')[-1].split())))
    x=read(b/'logs/logs'/f'{D}_{j}.json')
    u=arr(x['tan'])
    addt(u,[0]*g)
    L=orb(u)
    assert np.array_equal(L@H%q,orb(arr(x['cartier'])))
    print(D,j,'det tangent',det(L),'det log',det(orb(v)))
    assert det(L) and det(orb(v))
    V[D]+=v
for D in [-43,-31,-83]:
    V[D]%=q
    r=det(orb(V[D]));a.append(r)
    print(D,'sum det',r)
assert a==[64,6,180]
for f in sorted([*(b/'logs').glob('ss*.json'),*(e/'packet13').glob('log*.json'),*(e/'packet25').glob('jet*.json'),*(e/'packet25').glob('log*.json')]):
    rec=read(f)
    D=rec.get('D') or -int(f.stem[2:])
    j=rec['j']
    degree=2 if type(j)==list and j[1] else 1
    rows=rec.get('records') or rec.get('rows') or [rec]
    for row in rows:
        v=arr(row['log']);u=arr(row.get('tangent') or row.get('tan'))
        if v.ndim==2:
            if D!=-8 and degree==1:
                assert not (u[:,1].any() or v[:,1].any())
            addt(u[:,0],u[:,1])
            if degree==2:addt(u[:,0],-u[:,1]%q)
            v=v[:,0]
        else:addt(u,[0]*g)
        V[D]+=degree*v
    if D==-8:
        assert len(rows)==36 and np.count_nonzero(V[D]%q)>0
    V[D]%=q
assert len(tangents)==356
assert np.array_equal(V[-7]@(U-2*I)%q,V[-28])
lhs=V[-80]+2*V[-44]+2*V[-31]
rhs=(V[-20]+2*V[-11])@(U-I)+2*V[-11]+2*V[-31]
assert np.array_equal(lhs%q,rhs%q)
print('Distinct geometric tangents',len(tangents))
print('O(-8) half-trace error in',int(np.count_nonzero(V[-8]%q)),'coordinates')
print('PASS closed sums for Y(-28), F20')
Path('V.json').write_text(json.dumps({str(D):v.tolist() for D,v in V.items()}))
