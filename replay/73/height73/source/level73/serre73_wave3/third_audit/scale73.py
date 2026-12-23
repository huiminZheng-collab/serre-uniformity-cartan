"""Independent geometric scale check from Kodaira-Spencer ratios via cusp Wronskians."""
from source73 import *
sys.path.insert(0,str(base2/'logs'))
import points as pts
import sscenter as ss
def ordinary():
    K,r,j,delta,eps,e,orbit,reps,E=pts.prepare(-43,[232,1],-22,2)
    assert int(j)==61
    chars=[pow(eps,i,q) for i in range(p)]
    terms=[r([]) for _ in range(p)]
    for u in reps:
        z=(u[1]**2-5*u[0]**2)%p
        terms[z]+=E(*u).mul_low(E(*pts.times((1,1),u))+E(*pts.times((-1,1),u)),2)
    E.cache_clear()
    def value(w,i):
        return sum((2 if e!=orbit else 1)*int((t[i]/delta).trace())*(chars[w*a%p]+chars[-w*a%p]) for a,t in enumerate(terms))%q
    return [[value(w,i) for i in range(2)] for w in range(1,8)]
def local(D):
    if D=='-43':return ordinary()
    # Ratios of sections only. Multiplying by any common unit leaves them unchanged.
    ss.N=2
    j=ss.marks[D]['j']
    fs=ss.evaluate(j,ss.marks[D]['row'],448112+j)
    return [[int(f[i]) for i in range(2)] for f in fs[:7]]
def main():
    F=get(1,cut)
    P=load('pairs.json')
    B=[F[i].mul_low(F[j],cut) for i,j in P]
    pairs=[(k,j) for k in range(3) for j in range(len(B))]
    products=[F[k].mul_low(B[j],cut) for k,j in pairs]
    H=piv(rows(products,cut))
    assert len(H)==1068
    note('3M basis',len(H))
    Z=rows([products[i] for i in H],cut)
    idx=piv(Z.transpose())
    deriv=lambda w:w.derivative()*po([0,1])
    wr=[deriv(F[i]).mul_low(F[0],cut)-deriv(F[0]).mul_low(F[i],cut) for i in range(1,7)]
    W=rows(wr,cut)
    V=pick(Z.tolist(),idx).solve(pick(W.tolist(),idx))
    assert Z*V==W
    out={}
    for D,v in all_y.items():
        y=v['point']
        a=local(D)
        assert y[0] and a[0][0]
        for i in range(7):assert (y[0]*a[i][0]-y[i]*a[0][0])%q==0
        u=[y[i]*y[j]%q for i,j in P]
        tr=[u[j]*y[k]%q for k,j in [pairs[h] for h in H]]
        L=vec(mat([tr])*V)
        ratios=[]
        for i,w in enumerate(L,1):
            top=(a[0][0]*a[i][1]-a[0][1]*a[i][0])*pow(a[0][0],-2,q)%q
            if not w:assert top==0
            else:ratios.append(top*y[0]**2*pow(w,-1,q)%q)
        rho=load('image_results.json')[D]['rho']
        assert ratios and set(ratios)=={rho},(D,ratios,rho)
        note(D,ratios)
        out[D]=dict(derivatives=a,w=L,ratios=ratios)
    save('scale_checked.json',out)
    note('PASS')
if __name__=='__main__':main()
