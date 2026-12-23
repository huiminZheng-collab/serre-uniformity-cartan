from jmap79 import *
from functools import lru_cache
def mul(x,y):
    a,b=x;c,d=y
    return (a*c+3*b*d)%q,(a*d+b*c)%q
def add(x,y):return (x[0]+y[0])%q,(x[1]+y[1])%q
def sub(x,y):return (x[0]-y[0])%q,(x[1]-y[1])%q
def quotient(x,y):
    a,b=y;inv=np.array([pow(int(u),-1,q) for u in (a*a-3*b*b)%q],dtype=np.int64)
    return mul(x,(a*inv%q,-b*inv%q))
def pick(x,idx):return x[0][:,idx],x[1][:,idx]
def values(v,Z):return v[0]@Z%q,v[1]@Z%q
def evalprod(x,y,S):
    u,v=np.asarray(S,dtype=np.int64).T;return mul(pick(x,u),pick(y,v))
def rows(t,N):
    out=[]
    for f in t:
        w=list(map(int,f.coeffs()));out.append(w+[0]*(N-len(w)))
    return mat(out).transpose()
@lru_cache(None)
def coeffs(pivot=0):
    P,T=load('powers.json');Q=[];H=[];N=38
    assert c*N>3*mdeg
    for b in range(1,c+1):
        F=get(b,N);F2=[F[i].mul_low(F[j],N) for i,j in P];F3=[F[i].mul_low(F2[j],N) for i,j in T]
        theta=lambda t:t.derivative()*po([0,1])
        wr=[F[pivot].mul_low(theta(z),N)-z.mul_low(theta(F[pivot]),N) for z in F]
        Q+=rows(F3,N).tolist();H+=rows(wr,N).tolist()
    R=mat(Q);I=piv(R.transpose());assert len(I)==3*mdeg+1-g
    X=mat([Q[j] for j in I]).solve(mat([H[j] for j in I]));assert R*X==mat(H)
    note('cubic coefficients verified',len(Q),X.nrows(),X.ncols())
    return P,T,np.asarray(X.tolist(),dtype=np.int64)
def normpoint(v,pivot=0):
    v=[int(x) for x in v];a=v[pivot];assert a
    z=pow(a,-1,q);return tuple((x*z%q,0) for x in v)
def chart(R,S,pivot=0):
    U=np.asarray(list(S.keys()),dtype=np.int64);assert (U[:,pivot,0]==1).all() and not U[:,pivot,1].any()
    x=(U[:,:,0].copy(),U[:,:,1].copy());P,T,G=coeffs(pivot)
    V=evalprod(x,x,P);W=values(evalprod(x,V,T),G)
    assert not W[0][:,pivot].any() and not W[1][:,pivot].any()
    I=np.asarray(R['monomials'],dtype=np.int64);H=pick(x,I[:,0]);dH=pick(W,I[:,0])
    for k in range(1,7):
        Z=pick(x,I[:,k]);dH=add(mul(dH,Z),mul(H,pick(W,I[:,k])));H=mul(H,Z)
    weighted=lambda z,coeff:values(z,np.array(coeff,dtype=np.int64))
    D=weighted(H,R['den']);N=weighted(H,R['num']);j=quotient(N,D)
    print('chart j',np.stack(j,axis=1).tolist(),'expected',np.array(list(S.values())).tolist(),flush=True)
    assert np.array_equal(np.stack(j,axis=1),np.array(list(S.values())))
    z=sub(weighted(dH,R['num']),mul(j,weighted(dH,R['den'])));rho=quotient(D,z)
    assert not np.any((rho[0]==0)&(rho[1]==0));note('j chart and denominator nonzero at',len(S))
    F=values(x,np.asarray(read('basis.json')['C'],dtype=np.int64))
    return rho,mul(F,(rho[0][:,None]*p%q,rho[1][:,None]*p%q))
def run():
    tang=load('tangents.json');R=load('j0.json');records=[]
    for D,w in tang.items():
        pivot=0 if w['point'][0] else 1
        S={normpoint(w['point'],pivot):[w['j'],0]}
        rho,pred=chart(R,S,pivot)
        plain=np.asarray([w['tangent']],dtype=np.int64)
        target=np.stack((plain,np.zeros_like(plain)),axis=2);calc=np.stack(pred,axis=2)
        assert target.shape==calc.shape==(1,g,2)
        wrong=np.any(target!=calc,axis=(1,2));assert not wrong.any(),D
        records.append([int(D),w['j'],pivot,np.stack(rho,axis=1).tolist()[0]])
    save('scales.json',records)
    save('stage_scales.json',dict(stage='differential_scales',tested_discriminants=sorted(map(int,tang)),coordinates_checked=len(records)*g,pivots={str(r[0]):r[2] for r in records},remaining=sorted(set([-4,-8,-11,-16,-19,-67,-163])-set(map(int,tang)))))
    note('PASS',len(records),'centers,',len(records)*g,'tangent coordinates')
if __name__=='__main__':run()
