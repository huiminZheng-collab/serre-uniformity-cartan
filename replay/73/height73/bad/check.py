from graph import *
from collections import defaultdict
def base():
    table=json.loads(Path('graphs.json').read_text())
    m={int(i):r for i,r in table['M'].items()}
    c={int(i):r for i,r in table['c'].items()}
    indices={k:[i for i,t in enumerate(v) if t] for k,v in c.items()}
    results=defaultdict(int);obs=defaultdict(int);seen=set()
    for line in Path('norm.tsv').read_text().splitlines():
        a,b,n,i,j,v,x,y=map(int,line.split())
        assert (x or y) and (a,b,n,i,j) not in seen
        seen.add((a,b,n,i,j))
        count=m[n][indices[a][i]][indices[b][j]]
        assert v>=count
        results[a,b,n]+=(1+int(i>0))*v
        obs[a,b,n]+=(1+int(i>0))*count
    assert len(seen)==2532
    mixed=Path('../mixed')
    K={};H={}
    for name in ['unmarked.log','mixed.log']:
        for line in (mixed/name).read_text().splitlines()[1:]:
            a,b,n,e,_,_,_,h,k,*_=map(int,line.split())
            H[a,b,n,e]=h
            if name=='unmarked.log':K[a,b,n,e]=k
    for fn in mixed.glob('direct*.log'):
        for line in fn.read_text().splitlines():
            a,b,n,e,_,_,k1,k3,k5=map(int,line.split())
            K[a,b,n,e]=k1+k3+k5
    assert len(K)==len(H)==1899
    assert len(results)==len(obs)==633
    A=mm(m[q],m[q])
    for i in range(6):A[i][i]-=q
    ht=[]
    for a,b,n in sorted(results):
        for e,Y in enumerate([eye(6),m[q],A]):
            assert K[a,b,n,e]==mm(mm(mm([c[a]],m[n]),Y),tr([c[b]]))[0][0]
        J=results[a,b,n]
        r=obs[a,b,n]
        assert K[a,b,n,0]==r and J-r==H[a,b,n,0],(a,b,n,J,r,H[a,b,n,0])
        if J!=r:print('positive',a,b,n,J,r,J-r)
        ht.append([a,b,n,J,r,J-r])
    print('All 633 base intersections and 1899 geometric coincidences agree. First collision with zero horizontal',next(x for x in ht if x[3] and not x[-1]))
    Path('unlevelled.tsv').write_text('a b m J K H\n'+''.join(' '.join(map(str,r))+'\n' for r in ht))
def no_loop():
    # power sums of j' from Faber eigenrelations over F293
    J=jseries(20*42,q)
    C=[[1]]
    for r in range(1,43):
        C.append([sum(a*b for a,b in zip(C[-1],J[i::-1]))%q for i in range(43)])
    for D,x,excluded in [(7,141,2),(11,48,5),(28,212,13),(43,61,13),(163,88,13)]:
        A=J[:];A[1]-=x;G=[0]
        for i in range(1,len(A)):
            G.append((-i*A[i]-sum(a*b for a,b in zip(A[1:i],G[:0:-1])))%q)
        def trace(n,k):
            return sum(d*G[n*k//(d*d)] for d in range(1,k+1) if k%d==n%d==0)
        row=[]
        for n in (2,5,13,20):
            d=sigma(n)-(6 if n==20 else 0)
            V=[d]+[(trace(n,k)-(trace(5,k) if n==20 else 0))%q for k in range(1,d+1)]
            s=[0]+[sum(C[k][k-i]*V[i] for i in range(k+1))%q for k in range(1,d+1)]
            f=[1]
            for k in range(1,d+1):
                f.append(-sum(s[i]*f[k-i] for i in range(1,k+1))*pow(k,-1,q)%q)
            y=sum(a*pow(x,d-i,q) for i,a in enumerate(f))%q
            assert (y==0)==(n==excluded)
            row.append(y)
        print('D j Phi_cyc 2 5 13 20',-D,x,row)
def packets():
    for n,d in [(2,3),(5,6),(13,14),(20,36)]:
        total=0
        for t in range(math.isqrt(4*n)+1):
            for f in range(1,math.isqrt(4*n-t*t)+1):
                if (4*n-t*t)%(f*f):continue
                D=(t*t-4*n)//(f*f)
                if D%4 not in [0,1] or math.gcd((t-f*(D%2))//2,f)>1:continue
                e=pow(D,36,p)
                assert e
                if e==1 and t:continue
                assert D<-4
                h=0
                for a in range(1,math.isqrt(-D//3)+1):
                    for b in range(1-a,a+1):
                        if (b*b-D)%(4*a):continue
                        c=(b*b-D)//(4*a)
                        if c>=a and (a!=c or b>=0) and math.gcd(a,b,c)==1:h+=1
                inner=(e==72)*(1+int(t>0));outer=0 if t else 36+int(e==72)
                print('fixed',n,t,f,D,h,inner,outer)
                total+=(inner+outer)*h
        print('degree trace',total,d-total//2)
        assert total=={2:38,5:78,13:82,20:164}[n]
if __name__=='__main__':base();no_loop();packets()
