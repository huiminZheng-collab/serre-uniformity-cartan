"""All 26106 products, over 36 cusps. Verify the projective membership of all supplied points."""
from jets import *
f=np.load('cusps.npy')[:,:24,:]
P=[]
for D,u,v,t,l in pairs():
    P.append(v*pow(int(v[0,0]),-1,q)%q)
X,Y=np.stack(P).transpose(2,0,1)
def evals(i,j):
    V=np.empty((36,24,len(i)),dtype=np.int64)
    for k in range(24):
        V[:,k]=(f[:,:k+1,i]*f[:,k::-1,j]).sum(1)%q
    A=np.vstack([X[:,i]*X[:,j]+2*Y[:,i]*Y[:,j],X[:,i]*Y[:,j]+X[:,j]*Y[:,i]])%q
    return V.reshape(-1,len(i)),A
I=np.load('chart.npz')['I']
F,G=evals(I//228,I%228)
A,r=reduce(F.T,864)
assert len(r)==648
Z,I=reduce(np.hstack([F[r],np.eye(648,dtype=np.int64)]),648)
assert len(I)==648
H=(G@Z[:,648:]%q).astype(np.float64)
assert 648*292**2<2**53
i,j=np.triu_indices(228)
for k in range(0,len(i),1200):
    U,V=evals(i[k:k+1200],j[k:k+1200])
    assert np.array_equal(H@U[r].astype(np.float64)%q,V)
note('PASS rank',len(I),'products',len(i),'quadrics',len(i)-len(I),'supplied representatives',len(P))
