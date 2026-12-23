"""Test F^2 contraction on cached O_-64 open tangent. Does not compute long jets."""
from check import KDIR,QD,TD,HERE,R0,R1,orbs,F,T,action,p,q,np,json
from pathlib import Path
import sys
sys.path[:0]=[str(QD),str(KDIR/'rational_outer79')]
import rational_outer79 as rr
from outer_log79 import root_lift, factor_for, make_h
from points79 import points, times, lin, basis, chosen
from flint import nmod_mat
if not __debug__:raise RuntimeError("enable assertions")
h=factor_for(-64)[0][0]
K,R,j,delta,U,V,ep,e,r,ch=points(-64,h,150)
assert (e,r,ch,K.degree())==(40,20,2,40)
jj,lift=root_lift(-64,h)
theta=K(3).sqrt()
assert j==K(jj[0])+theta*jj[1] and theta.frobenius()==-theta
z=j/(j-1728)
E=rr.epos_function(R,R([-3*z*delta**2]),R([-2*z*delta**3]),U,V,1)
fr=pow(2*ch,-1,p),150*pow(2,-1,p)%p
reps=[];lookup={}
for i in range(p):
    for l in range(p):
        a=(i,l)
        if a==(0,0) or a in lookup:continue
        v=a
        for b in range(e):
            assert v not in lookup
            lookup[v]=(len(reps),b%r,1 if b<r else -1)
            v=times(fr,v)
        assert v==a
        reps.append(a)
assert len(reps)==156 and len(lookup)==6240
ctx={'reps':reps,'lookup':lookup,'r':r}
EE=[E(*a)[0] for a in reps]
corr=delta**(-((q*q-1)//2))
assert all(corr*x.frobenius(2)==E(*times(fr,a))[0] for a,x in zip(reps,EE))
h0=make_h(jj,(1,0),[(1,0)])[0]
coefficient=2*(K(int(h0[0]))+int(h0[1])*theta)/delta
tr_values=[int((K.gen()**i*coefficient).trace()) for i in range(80)]
trace=nmod_mat([tr_values[i:i+40] for i in range(40)],q)
FF=lin(K,lambda x:corr*x.frobenius(2))
assert FF*trace*FF.transpose()==trace and FF**r==lin(K,lambda x:-x)
Z=nmod_mat([list(map(int,x.to_list())) for x in EE],q)
M=[]
for i in range(r):
    M.append(np.array((Z*trace*Z.transpose()).tolist(),dtype=np.int64))
    trace=trace*FF.transpose()
def orbit_trace(orb):
    blocks={b:np.zeros(p,dtype=np.int64) for b,_ in chosen}
    for J in orb:
        for t,rows in enumerate(rr.ordinary_cases(ctx,J)):
            for b,i,nm,idx,sign in rows:
                blocks[b][nm]+=sign*M[t][i,idx]
    return np.array([sum((pow(ep,k*i%p,q)+pow(ep,-k*i%p,q))*x for i,x in enumerate(blocks[b]))%q for b,k in chosen])
def open_sum(orb,key,n):
    terms=[[K(v) for v in R[J][key]] for J in orb for R in (R0,R1)]
    assert all(len(x)==n for x in terms)
    total=[sum(w,K.zero()) for w in zip(*terms,strict=True)]
    assert len(total)==n and all(x.frobenius()==x for x in total)
    return np.array(list(map(int,total)),dtype=np.int64)
results=[]
for idx,orb in enumerate(orbs):
    raw=orbit_trace(orb)
    raw0=open_sum(orb,'raw',266)
    tan=raw@np.array(basis,dtype=np.int64)%q
    tan0=open_sum(orb,'open_tan',228)
    print('orbit',idx,'equal raw',int((raw==raw0).sum()),'equal tangent',int((tan==tan0).sum()),'tan',tan[:7],'direct geometry trace',tan0[:7],flush=True)
    assert np.array_equal(raw0,raw) and np.array_equal(tan,tan0)
    results.append(dict(orb=orb,tan=tan.tolist(),cartier_expected=(tan@T%q).tolist()))
(HERE/'expected.json').write_text(json.dumps(results,indent=1),encoding='utf8')
print('PASS constant coefficients only, no long-jet check.')

