from outer_log79 import *
import core79 as m
D=-48;h,_=factor_for(D)[0];env=setup(D,h,0,0)[:8]
E,d=coeff_jets(env,1);E=E[:,0,:]
def con(P):
    a,b=E.T;c,h=E[P,:].T
    return np.stack(mul2(mul2((a,b),(c,h)),d),axis=1)
kind,J,T=evaluate(env,con)[0];P=np.asarray(normalize(T),dtype=np.int64)
P=P[None,:,:]
m.setup(False)
I,L=m.R2;A=np.array(m.table(L),dtype=np.float64);B=np.array(m.table(m.cols(m.U,2*m.mdeg+1)),dtype=np.float64)
def products(ij):
    i,j=zip(*ij);x,y=P[:,:,0],P[:,:,1]
    return np.concatenate((x[:,list(i)]*x[:,list(j)]+3*y[:,list(i)]*y[:,list(j)],x[:,list(i)]*y[:,list(j)]+y[:,list(i)]*x[:,list(j)]))%q
J=products(m.P).astype(np.float64);H=np.rint(np.concatenate([B,J])@A)%q
from itertools import combinations_with_replacement
wrong=[]
for k,(i,j) in enumerate(combinations_with_replacement(range(266),2)):
    if k>=1000:break
    pol=np.zeros(2*m.mdeg+1,dtype=np.float64);a=m.W[i].mul_low(m.W[j],2*m.mdeg+1);pol[:len(a)]=list(map(int,a.coeffs()))
    expected=np.concatenate((pol,products([(i,j)]).ravel()))
    got=H@pol[I]
    if not np.array_equal(expected,got%q):wrong.append((i,j));break
print('quadric check',wrong,flush=True)
save('outer_point_debug.json',dict(P=P.tolist(),quadric_failures=wrong))
