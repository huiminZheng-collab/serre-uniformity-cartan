"""Join independent mixed height, CM, cusp certificates. No terminal answer file needed."""
from forms import *
from itertools import combinations
def orbit(v,T):
    A=[]
    for _ in range(193):A.append(v);v=v@T%q
    return arr(A)
def det3(m):
    a,b,c=m
    return int(sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3)))%q
def build():
    v={-int(k):arr(x)%q for k,x in read(Path('../disc/V.json')).items()}
    for k,x in read(s2/'logs/sums.json').items():assert np.array_equal(v[-int(k)],x)
    beta=arr(read(Path('../mixed/rebuilt_beta.log')))
    A,T,U=(arr(read(s2/f'curve/T{l}.json')) for l in (2,5,293))
    I=np.eye(193,dtype=np.int64)
    assert np.array_equal(beta,beta.T)
    A5=orbit(I[0],T)
    span=read(base/'serre73_wave1/rank/span73.json')['T']
    op={2:A,5:T,13:sol(A5,orbit(arr(span['13'])@A5%q,T)),20:(A@A%q-3*I)@T%q}
    assert np.array_equal(A5@op[20]%q,(orbit(arr(span['20'])@A5%q,T)-A5@T)%q)
    trace={2:-16,5:-33,13:-27,20:-46}
    for n,Z in op.items():
        assert np.trace(Z)%q==trace[n]%q
        assert not ((Z@beta-beta@Z.T)%q).any()
    F={2:2*v[7]+v[8],5:v[20]+2*v[11],13:v[52]+2*v[51]+2*v[43],20:v[80]+2*v[44]+2*v[31]}
    assert np.array_equal(F[20]%q,(F[5]@(A-I)+2*v[11]+2*v[31])%q)
    raw=read(Path('nu.json'))
    rows={}
    for d,a in zip([7,11,28,43,163],[[17,-77,33],[25,38,-31],[53,44,-50],[8,70,-53],[76,90,-91]]):
        tag=str(-d);y=Y[tag];e=arr(y['tangent'])
        log=read(s2/('logs/logs/-43_61.json' if d==43 else f'logs/ss{d}.json'))
        assert np.array_equal(e,log['tan' if d==43 else 'tangent'])
        ns=y['indices'];t=arr([trace[n] for n in ns]);L=arr(raw[tag])
        assert ns==[n for n in [2,5,13,20] if n!={7:2,11:5}.get(d,13)]
        r=e@beta%q
        Q=arr([r@(e@op[n]%q)%q for n in ns])
        b=sol(I-U,r[:,None])[:,0]
        H=arr([(F[n]-2*v[d]@op[n])@b%q for n in ns])
        D=(L-H)%q
        assert t@a==0 and Q@a%q==0 and D@a%q
        det=det3([t,Q,D])
        assert det
        survivors=[j for j in range(q) if all((t[i]*(D[k]+j*Q[k])-t[k]*(D[i]+j*Q[i]))%q==0 for i,k in combinations(range(3),2))]
        assert not survivors
        rows[tag]=dict(indices=ns,coeff=a,nu=L.tolist(),H=H.tolist(),Q=Q.tolist(),L=D.tolist(),
            nuZ=int(L@a%q),HZ=int(H@a%q),LZ=int(D@a%q),det=det)
        print(tag,rows[tag])
    Path('final.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert rows==read(s3/'fixed/five.json')
    print('All independent joins passed. 1465 parameters excluded.')
if __name__=='__main__':build()
