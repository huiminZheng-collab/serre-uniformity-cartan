"""Direct geometric identification of all 211 mixed-height operators, via 36 cusps."""
from bridge import *
for n in [8,20]:
    def rows(s):
        f=read(three/'packet25'/f'{s}{n}.json')
        return sorted((r['type'],r['P']) for r in f['rows'])
    assert rows('log')==rows('coords')
note('point sets from maps and log inputs agree for D=-8,-20')
def cuspall(a):
    C0=np.fromfile(f'../logs/cusp{a}.bin',dtype='<u2').reshape(d,-1).T[:1759].astype(np.float64)
    assert C0.shape==(1759,228) and C0.max()<q
    return (C0@B.astype(np.float64))%q
F=np.stack([cuspall(a) for a in range(1,37)])
assert np.array_equal(F[:,1:8].reshape(-1,g),U)
a,k=np.indices((36,7)).reshape(2,-1)+1
ms=[n for n in range(2,230) if n%p and isqrt(n)**2!=n]
assert len(ms)==211 and max(ms)*7<1759
K=Y[:-1].astype(np.float64)
Z,I=reduce(np.hstack([Y[:-1],id0]),g)
J=Z[:,g:].astype(np.float64)
assert len(I)==g and np.array_equal(K@J%q,id0)
V0=U.astype(np.float64)@J%q
for n in ms:
    # Right action: in row basis Y=(e_0 T^j)_j the image rows follow T=T5.
    s=np.stack([np.asarray(V[str(n)],dtype=np.int64)@Y[:-1]%q])
    H=[s[0]]
    for _ in range(g-1):H.append(H[-1]@T[5]%q)
    predicted=V0@np.stack(H).astype(np.float64)%q
    image=np.zeros_like(predicted)
    for b0 in range(1,8):
        if n%b0:continue
        c0=n//b0
        va=(a*b0*pow(c0,-1,p))%p
        pos=(k%b0)==0
        image[pos]+=b0*F[np.minimum(va[pos],p-va[pos])-1,(k[pos]//b0)*c0]
    assert np.array_equal(image%q,predicted),n
note('PASS direct geometric T_m rows',len(ms),'indices x 252 x 193 entries',len(ms)*252*g)
