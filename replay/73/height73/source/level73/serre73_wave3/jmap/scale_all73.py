"""Recover the actual frame from the rational j chart and 228 cubic Wronskians.
No torsion lifts or prescribed tangent normalizations used in predictions.
"""
from points73 import *
from plans import piv
def mul(x,y):
    a,b=x;c,d=y
    return (a*c+2*b*d)%q,(a*d+b*c)%q
def add(x,y):return (x[0]+y[0])%q,(x[1]+y[1])%q
def sub(x,y):return (x[0]-y[0])%q,(x[1]-y[1])%q
def quotient(x,y):
    a,b=y
    inv=np.array([pow(int(u),-1,q) for u in (a*a-2*b*b)%q],dtype=np.int64)
    return mul(x,(a*inv%q,-b*inv%q))
def pick(x,idx):return x[0][:,idx],x[1][:,idx]
def values(v,Z):return v[0]@Z%q,v[1]@Z%q
def evalprod(x,y,S):
    u,v=np.asarray(S,dtype=np.int64).T
    return mul(pick(x,u),pick(y,v))
def rows(t,N):
    out=[]
    for f in t:
        w=list(map(int,f.coeffs()))
        out.append(w+[0]*(N-len(w)))
    return mat(out).transpose()
def coeffs():
    # Use 36 cusp jets of length 36. 1296 > 1260 = deg 3M.
    P,T=load('../fixed/powers.json')
    Q=[];H=[]
    N=36
    for b in range(1,37):
        F=get(b,N)
        F2=[F[i].mul_low(F[j],N) for i,j in P]
        F3=[F[i].mul_low(F2[j],N) for i,j in T]
        theta=lambda t:t.derivative()*po([0,1])
        wr=[F[0].mul_low(theta(z),N)-z.mul_low(theta(F[0]),N) for z in F]
        Q+=rows(F3,N).tolist()
        H+=rows(wr,N).tolist()
    R=mat(Q)
    I=piv(R.transpose())
    assert len(I)==1068
    X=mat([Q[j] for j in I]).solve(mat([H[j] for j in I]))
    assert R*X==mat(H)
    note('cubic coefficients verified',len(Q),X.nrows(),X.ncols())
    return P,T,np.asarray(X.tolist(),dtype=np.int64)
def chart(R,S):
    U=np.asarray(list(S.keys()),dtype=np.int64)
    assert (U[:,0,0]==1).all() and not U[:,0,1].any()
    x=(U[:,:,0].copy(),U[:,:,1].copy())
    P,T,G=coeffs()
    V=evalprod(x,x,P)
    W=values(evalprod(x,V,T),G)
    assert not W[0][:,0].any() and not W[1][:,0].any()
    n=len(S)
    def weighted(z,coeff):
        return values(z,np.array(coeff,dtype=np.int64))
    # Compute directional derivatives on each degree-7 monomial.
    I=np.asarray(R['monomials'],dtype=np.int64)
    H=pick(x,I[:,0])
    dH=pick(W,I[:,0])
    for k in range(1,7):
        Z=pick(x,I[:,k])
        dH=add(mul(dH,Z),mul(H,pick(W,I[:,k])))
        H=mul(H,Z)
    D=weighted(H,R['den'])
    N=weighted(H,R['num'])
    j=quotient(N,D)
    assert np.array_equal(np.stack(j,axis=1),np.array([v[1] for v in S.values()]))
    z=sub(weighted(dH,R['num']),mul(j,weighted(dH,R['den'])))
    rho=quotient(D,z)
    assert not np.any((rho[0]==0)&(rho[1]==0))
    note('j unramified and chart nonzero at',n)
    F=values(x,np.asarray(read('basis.json')['C'],dtype=np.int64))
    return rho,mul(F,(rho[0][:,None]*p%q,rho[1][:,None]*p%q))
def expected():
    E={}
    def conjugate(P):return tuple((x,-y%q) for x,y in P)
    def record(P,T):
        P=tuple(map(tuple,P));T=tuple(map(tuple,T))
        assert len(T)==193 and P[0]==(1,0)
        for a,v in [(P,T),(conjugate(P),conjugate(T))]:
            if a in E:assert E[a]==v
            E[a]=v
    def simple(y,t):
        x=pow(y[0],-1,q)
        record([(u*x%q,0) for u in y],[(u,0) for u in t])
    for D,w in read('tangents.json').items():simple(w['point'],w['tangent'])
    for d,r in aux('logs/inners.json').items():
        for j,y in r:simple(y,aux(f'logs/logs/{d}_{j}.json')['tan'])
    for name in ['log8','log20','jet44_127','jet44_229','jet80_62','jet80_229']:
        for r in load(f'../packet25/{name}.json')['rows']:record(r['P'],r['tan'])
    coords={(r['D'],tuple(r['j']),tuple(r['axis'])):r['coord'] for r in load('../packet13/coords13.json')}
    for name in ['log51_212','log51_243','log52_233']:
        z=load(f'../packet13/{name}.json')
        for r in z['records']:record(coords[z['D'],tuple(z['j']),tuple(r['axis'])],r['tangent'])
    return E
def run():
    S=allpts()
    rho,pred=chart(load('j0.json'),S)
    E=expected()
    assert set(S)==set(E)
    target=np.asarray([E[r] for r in S],dtype=np.int64)
    calc=np.stack(pred,axis=2)
    assert target.shape==calc.shape==(356,193,2)
    wrong=np.any(target!=calc,axis=(1,2))
    assert not wrong.any(),[list(S.values())[i] for i in np.nonzero(wrong)[0][:10]]
    scale=np.stack(rho,axis=1).tolist()
    save('scales.json',[[d,j,k,b] for (d,j,k),b in zip(S.values(),scale)])
    note('PASS all',len(S),'geometric points, 193 tangent coordinates each,',len(S)*193,'entries')
if __name__=='__main__':run()
