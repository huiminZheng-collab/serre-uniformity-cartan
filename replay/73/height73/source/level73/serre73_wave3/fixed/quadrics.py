"""Check every quadratic equation on 356 distinct geometric points using independent full products.
All integer matrix products below have absolute entries bounded by 841 * 292^2.
"""
from fixed import *
from itertools import combinations_with_replacement as pairs
def allRows():
    R=[(z.name,z.r) for z in points()]
    for d in ['-28','-163']:R.append((d,rrow(read('tangents.json')[d]['point'])))
    for j,v in get(wave/'logs'/'inners.json')['-83']:R.append(('83',rrow(v)))
    for d in [44,80]:
        for o in data(f'../packet25/coords{d}.json'):
            for z in o['rows']:
                r=rrow(z['P'])
                assert (bar(r)==r)==(o['j'][1]==0)
                R.append((str(d),r))
    seen=set()
    for d,r in R:
        assert key(r) not in seen
        seen.update([key(r),key(bar(r))])
    say('closed',len(R),'distinct geometric points',len(seen))
    assert len(seen)==356 and len(R)==185
    return np.asarray([key(v) for d,v in R],dtype=np.int64)
def main():
    m.setup()
    V=allRows()
    X,Y=V[:,:,0],V[:,:,1]
    def products(ij):
        i,j=zip(*ij)
        return np.concatenate((X[:,i]*X[:,j]+2*Y[:,i]*Y[:,j], X[:,i]*Y[:,j]+Y[:,i]*X[:,j]),axis=0)%q
    # Interpolation in the 648 independent slots of the degree-two bundle.
    I,L=m.R2
    A=np.array(table(L),dtype=np.float64)
    J=products(m.P).astype(np.float64)
    B=np.array(table(cols(m.U,841)),dtype=np.float64)
    assert max(A.max(),J.max(),B.max())<=292
    H=np.rint(np.concatenate([B,J])@A)%q
    assert np.array_equal(np.rint(H@B[I])%q,np.concatenate([B,J]))
    Z=list(pairs(range(228),2))
    for off in range(0,len(Z),900):
        span=Z[off:off+900]
        pol=np.zeros((len(span),841),dtype=np.float64)
        for k,(i,j) in enumerate(span):
            a=m.W[i].mul_low(m.W[j],841)
            pol[k,:len(a)]=list(map(int,a.coeffs()))
        expected=np.concatenate((pol.T,products(span)))
        got=H@pol.T[I,:]
        assert np.array_equal(expected,got%q),off
        if off%4500==0:say('checked',off+len(span))
    say('PASS all',len(Z),'products and',len(Z)-len(m.P),'quadrics')
if __name__=='__main__':main()
