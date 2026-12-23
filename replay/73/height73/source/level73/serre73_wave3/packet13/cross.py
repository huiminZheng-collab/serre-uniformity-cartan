"""Cross-check with packet25: untwisted curve, fresh torsion basis and Fq^4 Hankel algorithm."""
from axes import *
sys.path.insert(0,str(here.parent/'packet25'))
from axis import split_torsion, inv2, normJ, det
from log25 import compute
def run():
    coords=read(here/'coords13.json')
    for lab in read(here/'axes13.json'):
        D=lab['D'];a,b=lab['j']
        source=read(here/f'log{-D}_{a}.json')
        F=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD')
        S=fq_default_poly_ctx(F)
        iota=F(2).sqrt()
        def emb(t):return F(t[0])+t[1]*iota
        j=emb(lab['j']);k=j/(j-1728)
        A,B=-3*k,-2*k
        U,V,eps,mat=split_torsion(F,A,B,2591+a)
        z=emb(lab['delta']).sqrt()
        def untwist(t):
            x,y=map(emb,lab[t])
            P=x/z**2,y/z**3
            assert P[1]**2==P[0]**3+A*P[0]+B
            return P
        P,Q=untwist('P'),untwist('Q')
        T=mat(lambda L:P if L==U else Q)
        assert pow(eps,det(T),q)==lab['ep']
        H=mm(mm(T,tuple(lab['H'])),inv2(T))
        if D==-51:
            Frob=mat(lambda L:tuple(x.frobenius() for x in L))
            assert mm(Frob,H)==neg(mm(H,Frob))
        marks=dict(Y=[],O=[])
        full={}
        check={}
        for u,v in zip((u for u in coords if u['j']==lab['j']),source['records']):
            J=normJ(mm(mm(T,tuple(u['axis'])),inv2(T)))
            assert v['axis']==u['axis']
            marks[u['kind']].append(J)
            full[J]=v
            check[J]=u['coord']
            if u['kind']=='Y':assert mm(H,J)==mm(J,H)
            else:assert mm(H,J)==neg(mm(J,H))
            if u['j']==[212,0]:
                old=np.array(read(base/'tangents.json')['-28']['point'])
                assert len(old)==228 and check[J]!=normalize(old,np.zeros_like(old))
        info=dict(D=D,j=lab['j'],lift=source['lift'],marks=marks)
        z=compute((F,S,j,iota,U,V,eps,info),checkcoords=False)
        assert len(z['rows'])==len(full)
        assert source['weights']==[list(w) for w in z['weights']]
        for u in z['rows']:
            J=u['J']
            assert check[J]==u['P']
            assert full[J]['log']==u['log'] and full[J]['tangent']==u['tan']
        print("MATCH",D,a,b,len(full),"change of basis",T,flush=True)
if __name__=='__main__':run()
