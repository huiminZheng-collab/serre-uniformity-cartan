"""Traces of O(-64) over F317 using four degree-20 orbits. All outputs are local."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
from time import monotonic
t0=monotonic()
from trace64 import *
from hashlib import sha256
from math import comb
from flint import fq_default_ctx
import sys
N=q+1
def stamp(*msg):print('t=',round(monotonic()-t0,2),*msg,flush=True)
def wlift(lift):
    m=q*q;u,v=lift
    phi=json.loads((QD/'phi.json').read_bytes())
    assert len(phi)==N+1
    f=[]
    for row in phi:
        a=b=0
        for t in row[::-1]:
            a,b=(a*u-3*b*v+t)%m,(b*u-a*v)%m
        f.append((a,b))
    gp=[(0,0)]*(N+1);gp[0]=f[-1]
    for i,rho in enumerate(f[-2::-1]):
        for k in range(i+1,-1,-1):
            x,y=gp[k-1] if k else rho
            a,b=gp[k]
            gp[k]=(x+a*u+3*b*v)%m,(y+a*v+b*u)%m
    assert gp[-1]==(1,0) and all(not(a%q or b%q) for a,b in gp[:-1])
    return [(a//q,b//q) for a,b in gp[-2::-1]]
weights=wlift(lift)
wl=make_h(jj,(1,0),weights)
wc=make_h(jj,(1,0),[(0,0)]*(q-1)+[(1,0),(0,0)])
assert len(wl)==len(wc)==N
stamp('weights',weights[:2],weights[-1])
Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
E318=rr.epos_function(R,-3*k*delta**2,-2*k*delta**3,U,V,N)
XYZ=np.empty((len(reps),N,40),dtype=np.float64)
for i,a in enumerate(reps):
    x=E318(*a);assert x[0]==EE[i]
    XYZ[i]=[list(map(int,x[kk].to_list())) for kk in range(N)]
    if i%50==0:stamp('jets',i)
assert np.all(XYZ==np.rint(XYZ)) and np.all((0<=XYZ)&(XYZ<q))
assert N*40*40*(q-1)**3<2**53
def arr(M):return np.asarray([[int(x) for x in row] for row in M.tolist()],dtype=np.float64)
# Linear functions satisfy trace_(K/Fq)(u*theta*v)==trace_(K/Fq)((theta*u)*v).
Mtheta=lin(K,lambda x:x*theta)
coeff=2/delta
tr_values=[int((K.gen()**i*coeff).trace()) for i in range(80)]
C=nmod_mat([tr_values[i:i+40] for i in range(40)],q)
assert FF*C*FF.transpose()==C and Mtheta*C==C*Mtheta.transpose()
def proc(v):
    X=XYZ.transpose(1,0,2).reshape(N,-1)
    def piece(rr):
        H=np.zeros((N,N),dtype=np.float64)
        for i in range(N):H[i,:N-i]=v[i:,rr]
        return np.ascontiguousarray((H@X).reshape(N,len(reps),40).transpose(1,0,2))
    Z=piece(0)+piece(1)@arr(Mtheta)
    assert np.all(Z==np.rint(Z))
    return (Z.astype(np.int64)%q).astype(np.float64)
def alltrace(name,weights):
    global M
    Z=proc(weights).reshape(-1,40)
    right=XYZ.reshape(len(reps),-1).T
    Cf=C;M.clear()
    for z in range(r):
        left=(Z@arr(Cf)).reshape(len(reps),-1)
        v=left@right
        assert np.max(np.abs(v))<2**53
        M.append(v.astype(np.int64)%q)
        Cf=Cf*FF.transpose()
    out=np.array([orbit_trace(orb) for orb in orbs])@np.array(basis,dtype=np.int64)%q
    stamp(name,out[:,:6].tolist())
    return out
expected=json.loads((HERE/'expected.json').read_bytes())
assert tuple(map(len,orbs))==(10,10,10,10)
expected_car=np.array([a['cartier_expected'] for a in expected])
cars=alltrace('cartier',wc)
print('Cartier mismatches',np.sum(cars!=expected_car,axis=1).tolist(),flush=True)
assert np.array_equal(cars,expected_car)
logs=alltrace('log',wl)
total=logs.sum(axis=0)%q
records=[]
for i,orb in enumerate(orbs):
    records.append(dict(Frob2_orbit=orb,degree=20,tan=expected[i]['tan'],log=logs[i].tolist(),cartier=cars[i].tolist(),cartier_pass=True))
cert=dict(D=-64,q=q,p=p,field_degree=40,geometric_degree=80,closed_points=4,
        Frob2_label_matrix=F.tolist(),records=records,v=total.tolist(),trace_calculated=True,
        limitations='Uses existing open geometry, support, height and weight conventions; not a proof of F16 or the full curve.',
        sha256={str(f.relative_to(KDIR)):sha256(f.read_bytes()).hexdigest() for f in [TD/'ordinary64_env0.json',TD/'ordinary64_env1.json',QD/'T317.json',QD/'phi.json',QD/'basis.json',QD/'chosen.json',QD/'support_packets.json',QD/'points79.py',KDIR/'rational_outer79/rational_outer79.py',QD/'outer_log79.py']})
(HERE/'O64_trace_candidate.json').write_text(json.dumps(cert,indent=1),encoding='utf8')
stamp('PASS four Frob orbits; total',total[:12].tolist())

