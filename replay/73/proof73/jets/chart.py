from check_basis import *
import ctypes as ct
from time import monotonic as clock
start=clock()
def note(*a):print(round(clock()-start,2),*a,flush=True)
lib=ct.CDLL('./matrix.so')
def reduce(A,stop):
    A=np.ascontiguousarray(A%q,dtype=np.int32)
    piv=np.zeros(min(A.shape),dtype=np.int32)
    r=lib.elim(ct.c_void_p(A.ctypes.data),*A.shape,stop,ct.c_void_p(piv.ctypes.data))
    return A,piv[:r]
d=228;N=155
def construct():
    F=[]
    for a in range(1,37):
        F.append(tate(a,N))
        if a%6==0:note('cusp',a)
    F=np.stack(F)
    assert np.array_equal(F[:,0],basis['A'])
    np.save('cusps.npy',F)
def charts():
    f=np.load('cusps.npy')
    # Series packed into 64-bit digits.
    mask=(1<<(64*N))-1
    def pack(a):return int.from_bytes(a.astype('<u8').tobytes(),'little')
    def unpack(a):return np.frombuffer((int(a)&mask).to_bytes(8*N,'little'),dtype='<i8')%q
    def times(a,b):return np.stack([unpack(x*y) for x,y in zip(a,b)])
    H=[];W=[];A=[]
    for z in f:
        h=[pack(v) for v in z.T]
        def theta(i):return pack(np.arange(N)*z[:,i]%q)
        W.append((unpack(h[0]*theta(1))-unpack(h[1]*theta(0)))%q)
        H.append(np.stack([unpack(x*y) for x in h[:4] for y in h],1))
        A.append(h[:2])
    A=np.array(A,dtype=object)
    H=np.stack(H);W=np.stack(W)
    G=H[:,:24].reshape(-1,4*d)
    M,I=reduce(G,4*d)
    assert len(I)==648 and not np.any(M[len(I):])
    J=np.delete(np.arange(4*d),I)
    relations=np.zeros((len(J),4*d),dtype=np.int64)
    relations[:,J]=np.eye(len(J),dtype=np.int64)
    relations[:,I]=-M[:len(I),J].T%q
    assert not np.any(G@relations.T%q)
    note('M2',len(I),len(J))
    def nextpow(HP,n):
        out=[]
        for z,(a,b) in zip(HP,A):
            l=[pack(v) for v in z.T]
            out.append(np.stack([unpack(x*a) for x in l]+[unpack(x*b) for x in l[-648:]],1))
        return np.stack(out)
    V=H[:,:,I]
    V=nextpow(V,1)
    D=V[:,:36].reshape(1296,-1)
    Y,ix=reduce(np.column_stack((D,W[:,:36].ravel())),D.shape[1])
    assert len(ix)==1068 and not Y[len(ix):,-1].any()
    Wr=np.zeros((2*648,),dtype=np.int64);Wr[ix]=Y[:len(ix),-1]
    assert not np.any((D@Wr-W[:,:36].ravel())%q)
    note('Wronskian',len(ix))
    for n in range(2,6):V=nextpow(V,n)
    # Solve for denominator vectors with sufficient vanishing. The first independent nonzero jD pair suffices.
    D=V[:,:73].reshape(36*73,-1)
    M,ix=reduce(D,D.shape[1])
    note('denominator rank',len(ix))
    assert len(ix)==2628
    K=np.delete(np.arange(D.shape[1]),ix)
    rng=np.random.default_rng(7309)
    den=np.zeros((D.shape[1],5),dtype=np.int64)
    den[K]=rng.integers(0,q,size=(len(K),5))
    den[ix]=(-M[:len(ix),K]@den[K])%q
    U=V@den%q
    assert not U[:,:73].any()
    D=V[:,:82].reshape(36*82,-1)
    Z=(U[:,73:]+744*U[:,:82]).reshape(36*82,-1)%q
    M,ix=reduce(np.column_stack((D,Z)),D.shape[1])
    assert len(ix)==2748 and not M[len(ix):,-5:].any()
    num=np.zeros_like(den);num[ix]=M[:len(ix),-5:]
    assert not np.any((D@num-Z)%q)
    note('numerator rank',len(ix))
    np.savez('chart.npz',R=relations,I=I,W=Wr,N=num,D=den)
if __name__=='__main__':
    if not Path('cusps.npy').exists():construct()
    charts()
