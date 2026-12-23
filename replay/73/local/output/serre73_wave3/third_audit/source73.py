"""Five single-pole logarithmic differentials at level 73.
No tangent or residue evaluation at a pole is needed: the missing residue is 1 by the residue theorem.
"""
from plans import *
from random import Random
cut=1261
dat=read('basis.json')
A=dat['A'];C=mat(dat['C'])
all_y=read('tangents.json')
tests=read('one_test.json')
def rows(F,N):
    z=[]
    for f in F:
        v=list(map(int,f.truncate(N).coeffs()))
        z.append(v+[0]*(N-len(v)))
    return mat(z).transpose()
def lin(v,F):return sum((f*int(a) for a,f in zip(v,F) if a),po([]))
def dot(u,v):return sum(int(a)*int(b) for a,b in zip(u,v))%q
def choose2(F):
    # 2M degree 840, h^0(2M)=648.
    pairs=[(i,j) for i in range(10) for j in range(i,h)]
    P=[F[i].mul_low(F[j],841) for i,j in pairs]
    H=piv(rows(P,841))
    assert len(H)==648
    return [pairs[i] for i in H]
def pick(M,L):return mat([M[i] for i in L])
def cross(B):
    X=rows(B,841)
    I=piv(X.transpose())
    assert len(I)==648
    return (I,pick(X.tolist(),I).inv())
def recover(S,X):
    I,R=S
    return R*pick(X.tolist(),I)
def solve_y(y,F,P,B,seed):
    rng=Random(seed)
    a=next(i for i,v in enumerate(y) if v)
    def random_v():
        v=[rng.randrange(q) for _ in range(12)]+[0]*(h-12)
        v[a]=(v[a]-dot(v,y)*pow(y[a],-1,q))%q
        assert not dot(v,y)
        return v
    for trial in range(8):
        s,t=random_v(),random_v()
        if not all(dot(s,cusp) for cusp in A):continue
        sf=lin(s,F);tf=lin(t,F)
        eq=rows([tf.mul_low(b,cut) for b in B]+[(-sf).mul_low(b,cut) for b in B],cut)
        K=kernel(eq)
        if K.ncols()!=h+1:continue
        assert not (eq*K).rank()
        U=mat(K.tolist()[:648])
        # U = s eta. Prescribe the constant coefficient of eta at all 36 cusps.
        R=mat([[v[i]*v[j]%q for i,j in P] for v in A])
        target=mat([[(-dot(s,v)*pow(36,-1,q))%q] for v in A])
        V=R*U
        J=piv(V)
        assert len(J)==36
        X=mat([[row[i] for i in J] for row in V.tolist()]).solve(target)
        sol=mat([[row[i] for i in J] for row in K.tolist()])*X
        u=vec(sol)[:648];v=vec(sol)[648:]
        assert not (eq*sol).rank()
        assert R*mat([u]).transpose()==target
        return dict(s=s,t=t,u=u,v=v)
    raise RuntimeError('denominator failed')
def main():
    F=get(1,cut)
    assert rows(F,421).rank()==228 and mat(A).rank()==35
    P=choose2(F)
    save('pairs.json',P)
    B=[F[i].mul_low(F[j],cut) for i,j in P]
    note('2M basis',len(B),'last i',P[-1][0])
    # These are the first 193 independent rows for the 36-cusp Cartier test.
    L=[(b,i) for i in range(1,70) for b in range(1,37) if i*q<lengths()[b]]
    F0={b:get(b,70) for b in range(1,37)}
    X=mat([[int(f[i]) for f in F0[b]] for b,i in L])*C
    note('rank at 6',pick(X.tolist(),range(216)).rank(),'full',X.rank())
    assert X.rank()==g
    I=piv(X.transpose())
    save('cartier_indices.json',[L[i] for i in I])
    note('Cartier rank',X.rank(),'excess',len(L)-len(I))
    H={}
    for D,z in all_y.items():
        H[D]=solve_y(z['point'],F,P,B,9700+int(D))
        note(D,'single-pole residue certified, dim 229')
    save('eta_raw.json',H)
    note('PASS')
if __name__=='__main__':main()
