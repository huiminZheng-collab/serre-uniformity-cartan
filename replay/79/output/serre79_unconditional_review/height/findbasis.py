from flint import fmpz_mat as Z,nmod_mat
from itertools import product,combinations_with_replacement
from fractions import Fraction
from math import lcm,isqrt
def count(A,B):
    arr=[0]*(B+1)
    d=[[Fraction(int(x)) for x in r] for r in A.tolist()]
    R=[]
    for j in range(4):
        w=[x/d[j][j] for x in d[j]]
        m=lcm(*(e.denominator for e in w[j:]))
        R.append((m,[int(e*m) for e in w[j+1:]],d[j][j]/(m*m)))
        for a in range(j+1,4):
            for b in range(j+1,4):
                d[a][b]-=d[j][j]*w[a]*w[b]
    L=lcm(*(c.denominator for m,line,c in R))
    R=[(m,line,int(c*L)) for m,line,c in R]
    def walk(j,y,val):
        m,r,c=R[j]
        k=sum(a*b for a,b in zip(y,r))
        h=isqrt((2*B*L-val)//c)
        for x in range(-((h+k)//m),1+(h-k)//m):
            t=val+c*(m*x+k)**2
            if j:walk(j-1,[x]+y,t)
            else: assert t%(2*L)==0;arr[t//(2*L)]+=1
    walk(3,[],0)
    return arr

def neigh(A):
    for v in product(range(2),repeat=4):
        a=Z([v])
        if int((a*A*a.transpose())[0,0])%4:continue
        w=list(map(int,(a*A).entries()))
        j=next((i for i in range(4) if w[i]%2),None)
        if j is None:continue
        i=next(k for k,r in enumerate(v)if r and k!=j)
        if int((a*A*a.transpose())[0,0])%8:a[0,j]+=2
        rows=[a.entries(),[4*(h==j) for h in range(4)]]
        rows.extend([[2*((k==h)+(w[k]%2)*(h==j)) for h in range(4)] for k in range(4) if k not in (i,j)])
        T=Z(rows)
        V=T*A*T.transpose()
        assert all(x%4==0 for x in V.entries())
        yield Z([[x//4 for x in r]for r in V.tolist()]).lll(rep='gram')
def forms():
    for a,b in combinations_with_replacement([1,2,4],2):
        yield Z([[2*a,1,0,0],[1,40//a,0,0],[0,0,2*b,1],[0,0,1,40//b]])
if __name__=='__main__':
    first=list(forms())
    allforms=first+[F for H in first for F in neigh(H)]
    V=[]; basis=[]; seen=set()
    for a in allforms+[F for H in allforms for F in neigh(H)]:
        assert a.det()==79**2
        adj=a.inv()*79
        assert all(x.denominator==1 for x in adj.entries())
        assert all(int(adj[i,i])%2==0 and int(a[i,i])%2==0 for i in range(4))
        w=count(a,19)[1:]
        if tuple(w) in seen:continue
        seen.add(tuple(w))
        if nmod_mat(V+[w],317).rank()>len(V):
            V.append(w)
            basis.append([[int(x)for x in r]for r in a.tolist()])
            print(len(V),w)
            if len(V)==7:break
    print(repr(basis))

