"""Check actual residues by evaluating the two numerators and two Wronskians."""
from part import *
from fixed import support_points,rrow
from core import source,dot,rows,solve,N
from flint import fq_default_ctx, fmpz_mod_poly_ctx

def points(name):
    if name=='O64':return support20.support(m.P,m.T)
    if name=='O16':
        obj=read('../agent79/O16_certificate.json')
        K=fq_default_ctx(q,20,'z',modulus=fmpz_mod_poly_ctx(q)(obj['field_modulus']),fq_type='FQ_NMOD')
        return [support20.Point20(K,r['P'],m.P,m.T) for r in obj['records']]
    if name=='O8':return [Point(closed_row(r['P']),name) for r in read('O8.json')['records']]
    if name=='Y55':return points55()
    if name=='remainder':return support_points()
    return [Point(rrow(source('tangents.json')[name[6:]]['point']),name)]
def ev(poly,monomials):
    return sum((x*y for x,y in zip(poly,monomials,strict=True) if x),0*monomials[0])
def verify(name,data):
    pts=points(name)
    S,T,U,V=[data[x] for x in ['s','t','u','v']]
    sf,tf=lin(S,m.W),lin(T,m.W)
    assert tf.mul_low(lin(U,m.U),N)==sf.mul_low(lin(V,m.U),N)
    parts=[f.mul_low(b,N) for f in (tf,sf) for b in m.U]
    rr=sum(pt.d for pt in pts)
    assert 2*len(m.U)-rows(parts,N).rank()==m.h+rr
    weights=[2 if pt.name=='Y-23' else 1 for pt in pts]
    degree=sum(w*pt.d for w,pt in zip(weights,pts,strict=True))
    assert degree==data['degree']
    for b0 in m.A:
        vals=[b0[i]*b0[j]%q for i,j in m.P]
        assert dot(S,b0) and (c*dot(U,vals)+degree*dot(S,b0))%q==0
        assert (c*dot(V,vals)+degree*dot(T,b0))%q==0
    def wr(f,F):
        a=(f.derivative()*F-f*F.derivative())*po([0,1])
        u=vec(solve(m.R3,rows([a],N)))
        assert lin(u,m.V)==a.truncate(N)
        return u
    D={i:(wr(sf,m.W[i]),wr(tf,m.W[i])) for i in {pt.h for pt in pts}}
    for pt,w in zip(pts,weights,strict=True):
        assert pt.r[pt.h]==1 and ev(S,pt.r)==0 and ev(T,pt.r)==0
        ds,dt=[ev(f,pt.v3) for f in D[pt.h]]
        assert ds!=0 and ev(U,pt.v2)==w*ds and ev(V,pt.v2)==w*dt
    note('PASS',name,rr,degree)
    return [rr,degree]
if __name__=='__main__':
    m.setup(cubic=True,verify_base=False)
    results={}
    for name in ['O8','O16','Y55','O64']:
        results[name]=verify(name,read(name+'/raw.json'))
    for name,data in read('raw.json').items():
        results[name]=verify(name,data)
    put('residue_check.json',results)
