from closed_log48 import *
from outer_log79 import idx
D=-44
def main():
    h,m=factor_for(D)[0];assert m==1
    K,R,j,delta,U,V,ep,info,mat=setup(D,h,ordinary_trace(D,h) if False else 5994,2)
    N=1;Z=R([j,1]);k=Z.mul_low((Z-1728).inverse_series_trunc(N),N)
    A,B=-3*k*delta**2,-2*k*delta**3;X,E=lift(R,A,B,U,N);Y,G=lift(R,A,B,V,N)
    def term(i,k):
        if not i:return G[k]
        if not k:return E[i]
        t=1 if k<=39 else -1;x,y=X[i];u,v=Y[min(k,p-k)]
        return E[i]+t*G[min(k,p-k)]+(t*v-y).mul_low((u-x).inverse_series_trunc(N),N)
    terms=[term(i,k)[0] for i,k in labels];J=info['marks']['Y'][0]
    sel=sorted(set(a for a,b in chosen));pick=[np.asarray([b for a,b in chosen if a==r],dtype=np.int64) for r in sel]
    tab=np.array([[2*(pow(ep,m*k,q)+pow(ep,-m*k,q))%q for k in range(40)] for m in range(40)],dtype=np.int64)
    chunks=[]
    for (r,m,P,e,Q,f),cols in zip(idx(J),pick):
        subtotal=[K.zero() for _ in range(40)]
        for ix,mm0,sgn in ((P,m,e),(Q,m,f)):
            for pos in range(ns):subtotal[int(mm0[pos])]+=terms[int(ix[pos])]*int(sgn[pos])
        for w in cols:chunks.append(sum((subtotal[a]*int(tab[w,a]) for a in range(1,40)),K.zero()))
    pivot=next(i for i,z in enumerate(chunks) if z);P=[z/chunks[pivot] for z in chunks]
    Rj=read(root/'j0.json');num=den=K.zero()
    for mon in Rj['monomials']:
        z=P[mon[0]]
        for u in mon[1:]:z=z*P[u]
        den+=Rj['den'][len(num)] if False else 0
    nums=[];dens=[]
    for mon in Rj['monomials']:
        z=P[mon[0]]
        for u in mon[1:]:z=z*P[u]
        nums.append(z);dens.append(z)
    num=sum((c*z for c,z in zip(Rj['num'],nums)),K.zero());den=sum((c*z for c,z in zip(Rj['den'],dens)),K.zero())
    print('raw44 j quotient',num/den,'expected',j,flush=True)
    assert num==j*den
    out=dict(D=D,P=[list(map(int,z.to_list())) for z in P],j=list(map(int,j.to_list())),jmap_pass=True)
    save('raw44_point.json',out)
    print('PASS raw cubic Y-44 projective point',flush=True)
if __name__=='__main__':main()
