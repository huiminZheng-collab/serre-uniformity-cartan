"""One integral trace-zero combination per disc; the residual scalar is NOT computed."""
from forms import *
from math import gcd
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def main():
    src=read('tangents.json')
    root=here.parent
    beta=mat(json.loads((root/'height'/'beta.json').read_bytes()))
    K=mat(read('T293.json'));T=mat(read('T5.json'));I=T**0
    inv=(I-K).inv()
    S=json.loads((root.parent/'serre73_wave1'/'rank'/'span73.json').read_bytes())['T']
    data={}
    for D,r in src.items():
        trip=r['indices'];Q=r['Q'];t=[{2:-16,5:-33,13:-27,20:-46}[n] for n in trip]
        assert t[-1]==-46 and gcd(*t)==1
        def find():
            for m in range(1,q):
                for a in range(-m,m+1):
                    for b in range(-m,m+1):
                        c,z=divmod(-t[0]*a-t[1]*b,t[2])
                        if z or max(abs(a),abs(b),abs(c))!=m:continue
                        if a<0 or (not a and b<0):continue
                        if dot((a,b,c),Q)%q==0:return [a,b,c]
            raise ValueError('no lift')
        h=find()
        assert dot(t,h)==0 and dot(Q,h)%q==0 and any(k%q for k in h)
        e=mat([r['tangent']])
        # R dot v(F_Z) - 2 R dot v(y)Z gives the height contribution.
        R=e*beta*inv.transpose()
        U=R.transpose()
        W=[]
        for i in range(g):
            W.append(vec(U))
            U=T*U
        Ry=mat([[0]*g])
        for n,c in zip(trip,h):
            z=mat([S[str(n)]])*mat(W)
            if n==20:z-=mat([S['5']])*mat(W)
            Ry+=(-2*c%q)*z
        assert R.rank()==1
        print(D,'in',trip,'Z',h,'trace',dot(t,h),'Q',dot(Q,h),'=293 x',dot(Q,h)//q,flush=True)
        data[D]=dict(indices=trip,coeff=h,trace=t,Q=Q,Rfix=vec(R),Rcenter=vec(Ry))
    write('one_test.json',data)
    print('READY 5 tests. Missing normalized third-kind values and fixed/center log contractions.')
if __name__=='__main__':main()
