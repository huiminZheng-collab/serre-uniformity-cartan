from points55 import *
from closed_log48 import verify
from ordinary64 import weights_at_lift
def compute(env,h,sgn):
    K,R,j,delta,U,V,ep,info=env
    if sgn==-1:
        frob=lambda Z:tuple(v.frobenius() for v in Z)
        env=(K,R,j.frobenius(),delta.frobenius(),frob(U),frob(V),ep,info)
    K,R,j,delta,U,V,ep,info=env
    jj,lift=L.root_lift(-55,h)
    jj=(jj[0],sgn*jj[1]%317)
    lift=(lift[0],sgn*lift[1]%(317**2))
    assert K(jj[0])+K(3).sqrt()*jj[1]==j
    assert delta==sgn*K(3).sqrt()
    wt=weights_at_lift(lift)
    E,d=coeff_jets(env,L.N)
    d=L.mul2(d,L.invj(0,sgn))
    h0=L.make_h(jj,d,[(1,0)])[0]
    wl=L.make_h(jj,d,wt)
    wc=L.make_h(jj,d,[(0,0)]*316+[(1,0),(0,0)])
    core.note('jets',jj,d)
    logs=L.bilinear(E,wl)
    cars=L.bilinear(E,wc)
    verify(env,wt,E,d,logs,cars)
    a,b=E[:,0,:].T
    ids=np.arange(L.ns)
    def con(P):
        c,d=E[P,0,:].T
        v=np.stack(L.mul2(L.mul2((a,b),(c,d)),h0),axis=1)
        return np.hstack((v,logs[ids,P],cars[ids,P]))
    (kind,J,Tmp),=L.evaluate(env,con)
    P=L.normalize(Tmp[:,:2])
    pair=np.array(Tmp.T @ np.array(basis,dtype=np.int64) % 317,dtype=np.int64).T
    T=np.asarray(core.source("T317.json"),dtype=np.int64)
    assert np.array_equal((pair[:,0]@T)%317,pair[:,4])
    assert np.array_equal((-pair[:,1]@T)%317,pair[:,5])
    core.note('Cartier passes',jj)
    return P,pair
def main():
    prior=json.loads((here/'points55.json').read_bytes())["records"]
    records=[]
    for i,(h,m) in enumerate(factor_for(-55)):
        env=axis(h,i)
        P,M=compute(env,h,1)
        assert P==prior[i]['P'] and np.array_equal(M[:,:2],prior[i]['tangent'])
        P1,N=compute(env,h,-1)
        assert P1==prior[i]['conjugateP'] and np.array_equal((M*np.array([1,-1]*3))%317,N)
        total=(M+N)%317
        assert not np.any(total[:,1::2])
        out={**prior[i], 'log':total[:,2].tolist(), 'cartier':total[:,4].tolist(),'tan':total[:,:2].tolist(),
             'raw_tan_log_cartier':M.tolist(),'geometry_scale_pass':True,'cartier_pass':True}
        records.append(out)
        (here/f'Y55_factor{i}.json').write_text(json.dumps(out))
    v=np.sum([row['log'] for row in records],axis=0)%317
    data=dict(D=-55,closed_points=2,records=records,v=v.tolist(),complete=True,scale_all=True,cartier_all=True)
    out=here/'Y55_certificate.json'
    if out.exists():assert data==json.loads(out.read_bytes())
    else:out.write_text(json.dumps(data))
    core.note('PASS Y55',v[:12])
if __name__=='__main__':main()
