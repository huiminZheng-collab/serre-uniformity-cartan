"""C2 outer labels at j=75 from the -8 centre, then trace via Frobenius."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from part import *
import numpy as np
import outer_log79 as L, sscenter79 as ss
from axis79 import mm,normJ,sq
from points79 import basis
import inspect
from scale79 import chart
def get_env(seed):
    K=ss.fq_default_ctx(q,4,'z',fq_type='FQ_NMOD')
    R=ss.fq_default_poly_ctx(K)
    j=75; p=79
    s=j*pow(1728-j,-1,q)%q
    A,B=3*s%q,2*s%q
    data=list(map(int,ss.table[ss.marks[-8]['row']-1].split()))
    assert data[0]==j
    (row,)=[(U,V,w) for U,V,w,readings in ss.symbols.points(q,A,B,0,K,10,ss.lg,ss.Random(seed)) if list(readings)==data[1:]]
    U,V,(aa,b,cc)=row
    t=b*pow(2,-1,p)%p
    H=normJ((-t%p,-cc%p,aa%p,t))
    assert sq(H)==(3,0,0,3)
    outer=[]
    for u in range(79):
        for v in range(1,79):
            J=(u,v,(3-u*u)*pow(v,-1,p)%p,-u%p)
            if normJ(J)==J and mm(H,J)==tuple(-x%p for x in mm(J,H)):outer.append(J)
    assert len(outer)==40
    eps=-ss.prime_function(U,V,K(A))/ss.prime_function(V,U,K(A))
    assert eps**79==1 and eps!=1 and eps.frobenius()==eps
    return (K,R,K(j),K.one(),U,V,int(eps),dict(marks=dict(Y=[H],O=outer)))

def main(seed):
    env=get_env(seed)
    z=inspect.getsource(L.coeff_jets)
    z=z.replace('even=(K.one(),delta)','even=(K.one(),iota)').replace('((odd,delta*odd)+even)','(even+(odd,iota*odd))')
    assert 'even+(odd,iota*odd)' in z
    exec(z,L.__dict__)
    E,d=L.coeff_jets(env,318)
    note('torsion jets ready',d)
    ss8=m.source('ss8.json')
    def wt(w):return L.make_h((75,0),d,[(i,0) for i in w])
    h0=wt([1])[0]
    ids=np.arange(L.ns)
    u,v=E[:,0,:].T
    def con(P):
        r,s=E[P,0,:].T
        y=np.stack(L.mul2(L.mul2((u,v),(r,s)),h0),axis=1)
        return np.hstack((y,logs[ids,P],cars[ids,P]))
    logs=L.bilinear(E,wt(ss8['weights']))
    cars=L.bilinear(E,wt([0]*316+[1,0]))
    note('bilinear done')

    T=np.asarray(m.source('T317.json'),dtype=np.int64)
    bas=np.asarray(basis,dtype=np.int64)
    outer={}
    for kind,J,row in L.evaluate(env,con):
        P=L.normalize(row[:,:2])
        t,ti,h,hi,k,ki=row.T@bas%q
        assert np.array_equal(t@T%q,k) and np.array_equal(-ti@T%q,ki)
        if kind=='Y':
            assert not np.any(row[:,1::2])
            assert t.tolist()==ss8['tangent'] and h.tolist()==ss8['log']
            note('PASS same-axis control')
        else:
            key=tuple(map(tuple,P))
            assert key not in outer
            outer[key]=dict(J=J,P=P,tan=np.stack([t,ti],axis=1).tolist(),log=np.stack([h,hi],axis=1).tolist(),cartier=np.stack([k,ki],axis=1).tolist())
    assert len(outer)==40
    put('raw8.json',list(outer.values()))
    note('PASS 40 Cartier rows')
    for pivot in {next(i for i,z in enumerate(r) if any(z)) for r in outer}:
        rows={key:[75,0] for key in outer if next(i for i,z in enumerate(key) if any(z))==pivot}
        rho,pred=chart(m.source('j0.json'),rows,pivot)
        for key,y in zip(rows,np.stack(pred,axis=2),strict=True):
            assert np.array_equal(y,np.array(outer[key]['tan']))
    note('PASS all geometric scales')

    S=set();records=[]
    for key,r in outer.items():
        if key in S:continue
        bar=tuple((x,-y%q) for x,y in key)
        for attr in ['tan','log','cartier']:
            assert [[x,-y%q] for x,y in r[attr]]==outer[bar][attr]
        S.update((key,bar))
        records.append(dict(**r,degree=1 if key==bar else 2))
    assert len(S)==40
    v=np.sum([np.asarray(r['log']) for r in outer.values()],axis=0)%q
    assert not np.any(v[:,1])
    put('O8.json',dict(seed=seed,records=records,v=v[:,0].tolist(),complete=True))
    note('PASS O8',len(records),v[:6,0])
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 227819)
