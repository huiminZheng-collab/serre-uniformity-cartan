from outer_log79 import *
D=-48;h,m=factor_for(D)[0];env=setup(D,h,0,0)[:8]
K,R,j,delta,U,V,ep,info=env;N=q+1
Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
A,B=[R(z) for z in model(j,delta,D)];X,E=lift(R,A,B,U,N);Y,G=lift(R,A,B,V,N)
def term(i,k):
    if not i:return G[k]
    if not k:return E[i]
    t=1 if k<=39 else -1;x,y=X[i];u,v=Y[min(k,p-k)]
    return E[i]+t*G[min(k,p-k)]+(t*v-y).mul_low((u-x).inverse_series_trunc(N),N)
terms=[term(i,k) for i,k in labels]
J=info['marks']['O'][0];sel=sorted(set(a for a,b in chosen));pick=[np.asarray([b for a,b in chosen if a==r],dtype=np.int64) for r in sel]
tab=np.array([[2*(pow(ep,m*k,q)+pow(ep,-m*k,q))%q for k in range(40)] for m in range(40)],dtype=np.int64)
chunks=[]
for (r,m,P,e,Q,f),cols in zip(idx(J),pick):
    subtotal=[R([]) for _ in range(40)]
    for ix,mm0,sgn in ((P,m,e),(Q,m,f)):
        for pos in range(ns):subtotal[int(mm0[pos])]+=terms[int(ix[pos])]*int(sgn[pos])
    for w in cols:chunks.append(sum((subtotal[a]*int(tab[w,a]) for a in range(1,40)),R([])))
inv=nmod_poly([12*j,12],q) if False else R([12*j,12]).inverse_series_trunc(N)
chunks=[f.mul_low(inv,N) for f in chunks]
T=nmod_mat(read(root/'T317.json'),q).tolist();C=read(root/'basis.json')['C']
for ix in (0,1,2,100,227):
    car=sum((chunks[jx][q-1]*C[jx][ix] for jx in range(266)),K.zero())
    lhs=car;rhs=sum((chunks[k][0]*C[k][jx]*T[ix][jx] for k in range(266) for jx in range(228)),K.zero())
    print('direct cartier coordinate',ix,lhs==rhs,lhs,rhs,flush=True)
print('DIRECT_CHECK_DONE',flush=True)
