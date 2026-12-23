"""Solve a 193-dimensional linear system for each height map.
Needs numpy >= 1.20 and the archived Hecke and logarithm inputs.
"""
import json
from pathlib import Path
import numpy as np
if not __debug__:raise RuntimeError("enable assertions")
q=293;g=193
root=Path("../evidence/source/level73")
def load(filename):return json.loads((root/filename).read_text())
def mat(x):
    X=np.array(x,dtype=np.int64)
    assert X.min()>=0 and X.max()<q
    return X
def inverse(M):
    assert M.shape==(g,g)
    X=np.hstack((M,np.eye(g,dtype=np.int64)));d=1
    for j in range(g):
        t=j+np.nonzero(X[j:,j])[0][0]
        if j!=t:d=-d;X[[t,j]]=X[[j,t]]
        a=int(X[j,j])
        d=d*a%q
        X[j]=X[j]*pow(a,-1,q)%q
        # Eliminate in every other row.
        v=X[:,j].copy();v[j]=0
        X[:,j:]=(X[:,j:]-v[:,None]*X[None,j,j:])%q
    assert np.array_equal(M@X[:,g:]%q,np.eye(g,dtype=np.int64))
    return X[:,g:],d
T=mat(load("serre73_wave2/curve/T5.json"))
v={-int(k):mat(u) for k,u in load("serre73_wave2/logs/sums.json").items() if k in ("-43","-31","-83")}
def krylov(v):
    M=np.empty((g,g),dtype=np.int64);M[0]=v
    for i in range(1,g):M[i]=M[i-1]@T%q
    return M
K={a:krylov(v[a]) for a in v}
Kt={a:inverse(K[a]) for a in K}
print("cyclic determinants",{a:d for a,(_,d) in Kt.items()})
s=load("serre73_wave1/rank/span73.json")
tab={int(k):x for k,x in s["T"].items()}
ms=s["selected"]
A=mat([tab[m] for m in ms]);Ainv,d=inverse(A)
print("selected determinant",d)
for l in [2,3,5,q]:
    op=mat(load(f"serre73_wave2/curve/T{l}.json"))
    assert np.array_equal(op@T%q,T@op%q)
    for a in v:assert np.array_equal(v[a]@op%q,mat(tab[l])@K[a]%q)
data={}
for line in Path("mixed.tsv").read_text().splitlines():
    a,b,m,*_,h=map(int,line.split())
    data.setdefault((a,b),{})[m]=h
assert len(data)==3 and all(len(x)==211 for x in data.values())
common=None
for (a,b),f in data.items():
    # f_m = A_m V_a beta v_b^t, so solve directly for w=beta v_b^t.
    w=(Kt[a][0]@Ainv%q)@mat([f[m] for m in ms])%q
    # T beta = beta T^t then determines beta V_b^t by propagating w.
    U=np.empty((g,g),dtype=np.int64)
    U[:,0]=w
    for i in range(1,g):U[:,i]=T@U[:,i-1]%q
    B=U@Kt[b][0].T%q
    assert np.array_equal(B,B.T) and np.array_equal(T@B%q,B@T.T%q)
    assert np.array_equal((mat([tab[m] for m in f])@K[a]%q)@B@v[b]%q,mat(list(f.values())))
    print(a,b,"det beta",inverse(B)[1],"initial",B[0,:6].tolist())
    if common is None:common=B
    assert np.array_equal(common,B)
Path("beta-recovered.json").write_text(json.dumps(common.tolist(),separators=(',',':')))
assert np.array_equal(common,mat(load("serre73_wave2/height/beta.json")))
print("PASS three independent systems agree, all 37249 beta entries match archive")
