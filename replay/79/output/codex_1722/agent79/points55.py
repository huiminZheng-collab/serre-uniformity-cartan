from axes55 import *
import outer_log79 as L, numpy as np
from closed_log48 import conj_point
from scale79 import chart
from points79 import basis,lift,p,q
from forms79 import mat,piv

def coeff_jets(env,N):
    # Every weight-one jet lies in lambda * F_(q^2).  Express it in this
    # two-dimensional subspace, checking all four ambient coordinates.
    K,R,j,delta,U,V,ep,info=env
    z=R([j,1])
    k=z.mul_low((z-1728).inverse_series_trunc(N),N)
    A,B=-3*k*delta**2,-2*k*delta**3
    X,E=lift(R,A,B,U,N)
    Y,G=lift(R,A,B,V,N)
    def term(i,k):
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=39 else -1
        x,y=X[i]
        u,v=Y[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*v-y).mul_low((u-x).inverse_series_trunc(N),N)
    z0=K([1,1,1,1])
    lam=K.one() if U[1].frobenius(2)==U[1] else z0-z0.frobenius(2)
    assert lam and all(x.frobenius(2)==x and (y/lam).frobenius(2)==y/lam for x,y in (U,V))
    iota=K(3).sqrt()
    def coordinates(A,w):
        M=mat([flat(w),flat(iota*w)])
        I=piv(M)
        assert len(I)==2
        W=mat([[M.tolist()[r][i] for i in I] for r in range(2)])
        values=(A[...,I]@np.array(W.inv().tolist(),dtype=np.int64))%q
        assert np.array_equal(values@np.array(M.tolist(),dtype=np.int64)%q,A)
        return values
    coeff=np.empty((L.ns,N,K.degree()),dtype=np.int64)
    for index,(i,k) in enumerate(L.labels):
        f=term(i,k)
        coeff[index]=[flat(f[a]) for a in range(N)]
    return coordinates(coeff,lam),coordinates(np.array(flat(lam**2),dtype=np.int64),K.one())
def point(h,index):
    env=axis(h,index)
    K,R,j,delta,U,V,ep,info=env
    E,d=coeff_jets(env,1)
    d=L.mul2(d,L.invj(0,1))
    jj,lift=L.root_lift(-55,h)
    h0=L.make_h(jj,d,[(1,0)])[0]
    a,b=E[:,0,:].T
    def con(P):
        c,d=E[P,0,:].T
        return np.stack(L.mul2(L.mul2((a,b),(c,d)),h0),axis=1)
    (kind,J,Tmp),=L.evaluate(env,con)
    P=L.normalize(Tmp)
    pair=np.array(Tmp.T @ np.array(basis,dtype=np.int64) % 317,dtype=np.int64).T
    core.note('POINT',index,jj,P[:3],pair[:3])
    return dict(J=J,P=P,conjugateP=conj_point(P),j=jj,tangent=pair.tolist())
if __name__=='__main__':
    records=[point(h,i) for i,(h,m) in enumerate(factor_for(-55))]
    out=here/'points55.json'
    if out.exists():assert json.loads(out.read_bytes())==json.loads(json.dumps(dict(records=records)))
    else:out.write_text(json.dumps(dict(records=records)))
    for rec in records:
        P=rec['P']
        pivot=next(i for i,x in enumerate(P) if any(x))
        rho,pred=chart(core.source('j0.json'),{tuple(map(tuple,P)):list(rec['j'])},pivot)
        assert np.array_equal(np.array(rec['tangent']),np.stack(pred,axis=2)[0])
    print('PASS geometry')
