from closed_log48 import *
h,m=factor_for(D)[0];env=setup(D,h,0,0)[:8]
K,R,j,delta,U,V,ep,info=env;z,wt=weight_data(False)
E,d=coeff_jets(env,1);h0=make_h(z['j'],d,[(1,0)])[0]
expected=mul2(d,invj(*z['j']));expected=(expected[0]*pow(12,-1,q)%q,expected[1]*pow(12,-1,q)%q)
print('d',d.tolist(),'h0',h0.tolist(),'expected',expected,flush=True)
print('E first',E[:4,0].tolist(),flush=True)
save('first48_tangent_units.json',dict(d=d.tolist(),h0=h0.tolist(),expected=list(expected),h0_pass=h0.tolist()==list(expected),E_first=E[:4,0].tolist()))
