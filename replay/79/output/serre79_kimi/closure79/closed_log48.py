from outer_log79 import weights as weight_algorithm
from outer_log79 import coeff_jets,make_h,bilinear,evaluate,normalize,flat,mul2,invj,labels,ns,N,model,setup,factor_for
from points79 import *
import numpy as np
from math import comb
import scale79 as geometric_scale
from packets79 import root_data
D=-48
def weight_data(conjugate=False,D=-48):
    factor=[233,41,1] if D==-48 else factor_for(D)[0][0]
    z=root_data(D,factor)
    if conjugate:
        z['j'][1]=-z['j'][1]%q;z['lift'][1]=-z['lift'][1]%(q*q)
    u,v=z['lift'];M=q*q;phi=read(root/'phi.json');assert len(phi)==N+1
    f=[]
    for row in phi:
        a=b=0
        for t in row[::-1]:a,b=(a*u-3*b*v+t)%M,(b*u-a*v)%M
        f.append((a,b))
    gp=[(0,0)]*(N+1);gp[0]=f[-1]
    for i,r in enumerate(f[-2::-1]):
        for k in range(i+1,-1,-1):
            x,y=gp[k-1] if k else r;a,b=gp[k];gp[k]=(x+a*u+3*b*v)%M,(y+a*v+b*u)%M
    powers=[(1,0)]
    for i in range(N):
        x,y=powers[-1];powers.append(((u*x+3*y*v)%M,(v*x+u*y)%M))
    for i in range(N+1):
        a=b=0
        for k in range(i,N+1):
            x,y=powers[k-i];c,d=f[k];e=comb(k,i);a+=e*(x*c+3*y*d);b+=e*(x*d+y*c)
        assert gp[i]==(a%M,b%M)
    assert gp[-1]==(1,0) and all(not(a%q or b%q) for a,b in gp[:-1])
    wt=[(a//q,b//q) for a,b in gp[-2::-1]];assert any(wt[-1])
    return z,wt
def verify(env,wt,E,d,logs,cars):
    K,R,j,delta,U,V,ep,info=env;w=K(3).sqrt()
    def ext(a,b):return K(int(a))+w*int(b)
    W=[ext(a,b) for a,b in wt];scale=R([12*j,12]).inverse_series_trunc(N)*ext(*d)
    rng=Random(11990-info['D'])
    def poly(i):return R([ext(a,b) for a,b in E[i]])
    for _ in range(31):
        i,k=rng.randrange(ns),rng.randrange(ns);Z=poly(i).mul_low(poly(k),N).mul_low(scale,N)
        A=sum((W[h]*Z[h] for h in range(N)),K.zero())
        assert ext(*logs[i,k])==A and ext(*cars[i,k])==Z[q-1]
    print('PASS 31 direct FLINT convolution pairs',info['D'],flush=True)
def open_compute(env,conjugate=False,D=-48):
    start=monotonic();K,R,j,delta,U,V,ep,info=env;z,wt=weight_data(conjugate,D)
    assert K(z['j'][0])+K(3).sqrt()*z['j'][1]==j
    info=dict(info);info['j']=z['j'];info['lift']=z['lift'];env=K,R,j,delta,U,V,ep,info
    E,d=coeff_jets(env,N);print('jets',info['D'],conjugate,E.shape,flush=True)
    d=mul2(d,invj(0,1))
    h0=make_h(z['j'],d,[(1,0)])[0];wl=make_h(z['j'],d,wt);wc=make_h(z['j'],d,[(0,0)]*(q-1)+[(1,0),(0,0)])
    logs=bilinear(E,wl);cars=bilinear(E,wc);verify(env,wt,E,d,logs,cars)
    a,b=E[:,0,:].T;ids=np.arange(ns)
    def con(P):
        v,t=E[P,0,:].T;T=np.stack(mul2(mul2((a,b),(v,t)),h0),axis=1)
        return np.hstack((T,logs[ids,P],cars[ids,P]))
    rows=[];B=np.asarray(basis,dtype=np.int64)
    for kind,J,Tmp in evaluate(env,con):
        P=normalize(Tmp[:,:2]);TR,TI,LR,LI,CR,CI=(Tmp.T@B)%q
        rows.append(dict(type=kind,J=J,P=P,tan=np.stack((TR,TI),axis=1).tolist(),log=np.stack((LR,LI),axis=1).tolist(),cartier=np.stack((CR,CI),axis=1).tolist()))
    return dict(**info,rows=rows,weights=wt)
def conj_point(P):return [[a,-b%q] for a,b in P]
def main(seed=0,tag=''):
    h,m=factor_for(D)[0];assert m==1
    K,R,j,delta,U,V,ep,info,mat=setup(D,h,0,0,seed)
    env0=(K,R,j,delta,U,V,ep,info)[:8]
    jc=j.frobenius();dc=delta.frobenius();Uc=tuple(x.frobenius() for x in U);Vc=tuple(x.frobenius() for x in V)
    env1=K,R,jc,dc,Uc,Vc,ep,info
    z0=open_compute(env0,False);z1=open_compute(env1,True)
    save(f'closed48_open_roots{tag}.json',[z0,z1])
    lookup={tuple(r['J']):r for r in z1['rows']};T317=np.asarray(read(root/'T317.json'),dtype=np.int64)
    orbit=json.loads((root/'orbit48.json').read_bytes());assert orbit['orbit_lengths']==[1]*39
    records=[];passed=True
    for r in z0['rows']:
        s=lookup[tuple(r['J'])]
        assert conj_point(s['P'])==r['P']
        tan=(np.asarray(r['tan'])-np.asarray(conj_point(s['tan'])))%q
        log=(np.asarray(r['log'])-np.asarray(conj_point(s['log'])))%q
        car=(np.asarray(r['cartier'])-np.asarray(conj_point(s['cartier'])))%q
        tan[:,1]=0;log[:,1]=0;car[:,1]=0
        ok=np.array_equal((tan[:,0]@T317)%q,car[:,0]) and np.array_equal((-tan[:,1]@T317)%q,car[:,1])
        Rj=read(root/'j0.json');j0=z0['j'];j1=z1['j']
        pivot=next(i for i,z in enumerate(r['P']) if any(z))
        rho0,pred0=geometric_scale.chart(Rj,{tuple(map(tuple,r['P'])):j0},pivot)
        rho1,pred1=geometric_scale.chart(Rj,{tuple(map(tuple,s['P'])):j1},pivot)
        geo=np.stack(pred0,axis=2)[0]
        scale_ok=np.array_equal(np.asarray(r['tan']),geo) and np.array_equal(tan[:,0],2*geo[:,0]%q) and not tan[:,1].any()
        passed=passed and ok and scale_ok
        records.append(dict(J=r['J'],P=r['P'],conjugateP=s['P'],tan=tan.tolist(),log=log.tolist(),cartier=car.tolist(),cartier_trace_pass=bool(ok),scale_trace_pass=bool(scale_ok)))
    v=np.sum(np.asarray([r['log'] for r in records],dtype=np.int64),axis=0)%q
    out=dict(D=-48,closed_points=len(records),complete=passed,cartier_all=all(r['cartier_trace_pass'] for r in records),scale_all=all(r['scale_trace_pass'] for r in records),records=records,v=v.tolist())
    save(f'closed48_certificate{tag}.json',out)
    save(f'stage_closed48{tag}.json',dict(stage='closed_outer_logarithm',D=-48,complete=passed,orbits=39,cartier=out['cartier_all'],scale=out['scale_all'],seed=seed))
    print('CLOSED48',passed,'cartier',out['cartier_all'],'scale',out['scale_all'],'v',v[:,:8].tolist(),flush=True)
if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 0,sys.argv[2] if len(sys.argv)>2 else '')
