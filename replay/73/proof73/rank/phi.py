"""Verify modular-polynomial certificate and every available log weight."""
from pathlib import Path
import hashlib,json
from math import comb
assert __debug__
q=293;m=q*q
assert pow(2,(q-1)//2,q)==q-1
root=Path('../evidence/source/level73')
wave2=root/'serre73_wave2'
wave3=root/'serre73_wave3'
def read(f):
    buf=f.read_bytes()
    print(f.name,hashlib.sha256(buf).hexdigest(),flush=True)
    return json.loads(buf)
def polynomial():
    G,S=read(wave2/'logs/phi_rat.json')
    assert len(G)==317 and len(S)==25 and S[-1]==1 and all(0<=x<q for x in G+S)
    assert list(map(int,Path('logs/phi-rational.txt').read_text().split()))==G+S
    assert '86167 coefficients PASS' in Path('logs/laurent.out').read_text()
    A=read(wave2/'logs/phi.json')
    assert len(A)==q+2 and all(len(r)==q+2 for r in A)
    R=[0]*(m+q+1)
    for i,row in enumerate(A):
        for j,a in enumerate(row):
            assert 0<=a<m and A[j][i]==a
            b=int((i,j) in ((0,q+1),(q+1,0)))-int((i,j) in ((1,1),(q,q)))
            if max(i,j)==q+1: assert a==b;continue
            assert (a-b)%q==0
            R[i+q*j]+=(a-b)//q
    T=[0]*(len(R)+len(S)-1)
    for i,a in enumerate(R):
        if a:
            for j,b in enumerate(S):T[i+j]+=a*b
    for i,c in enumerate(G):
        T[i+1]+=c;T[i+m]-=c
    assert all(v%q==0 for v in T)
    print('symmetric, monic, R(X,X^293) S(X) = (X^85849-X) G(X), PASS')
    return A
def ev(P,x,N=m):
    a,b=0,0;u,v=x
    for c in reversed(P):a,b=(a*u+2*b*v+c)%N,(a*v+b*u)%N
    return a,b
def conj(x,N=m):return (x[0],-x[1]%N)
def weights(A,x):
    # u is the target lift. The source is sigma(u).
    v=conj(x)
    vals=[ev(row,v) for row in A]
    # Taylor coefficients by repeated synthetic division with remainder at x.
    w=[]
    for i in range(q+2):
        a,b=vals[-1];u,r=x
        new=[(a,b)]
        for c,d in reversed(vals[:-1]):
            a,b=(a*u+2*b*r+c)%m,(a*r+b*u+d)%m
            new.append((a,b))
        if i==q+1:assert (a,b)==(1,0)
        else:
            assert a%q==0 and b%q==0
            w.append([a//q,b//q])
        vals=new[-2::-1] if len(new)>1 else []
    return w[::-1]
def pairs(a):return [a,0] if type(a)==int else a
def run():
    A=polynomial()
    classes=read(Path('logs/classes.json'))
    packets=read(wave2/'divisors/packets.json')
    pts={}
    for D,records in packets.items():
        H=classes[D]
        roots={}
        for rec in records:
            x=tuple(rec['lift'])
            assert tuple(rec['j'])==tuple(c%q for c in x)
            assert ev(H,x)==(0,0)
            assert ev([k*c for k,c in enumerate(H)][1:],x,q)!=(0,0)
            for y in {x,conj(x)}:
                key=tuple(c%q for c in y)
                assert key not in roots and key not in {(0,0),(1728%q,0)}
                roots[key]=y
            pts[(int(D),min(x,conj(x)))]=True
        assert len(roots)==len(H)-1
    for D,s,sg,H,fac in read(wave2/'logs/cases.json'):
        assert H==classes[str(D)] and s==1 and sg==-1
        for h,tr in fac:
            j=-h[0]%q
            k=j*pow(j-1728,-1,q)%q
            tt=-sum({q-1:-1,0:0,1:1}[pow(x**3-3*k*x-2*k,(q-1)//2,q)] for x in range(q))
            assert tt==tr and tt%q and pow(tt*tt-4,36,73)==72
    files=sorted((wave2/'logs/logs').glob('*.json'))+sorted((wave2/'logs').glob('ss*.json'))
    for sub in ('packet13','packet25'):
        for tag in ('log','jet'):
            files.extend(sorted((wave3/sub).glob(tag+'*.json')))
    targets={}
    for f in files:
        data=read(f)
        x=tuple(pairs(data['lift']))
        D=int(data['D']) if 'D' in data else -int(f.stem[2:])
        assert pairs(data['j'])==[z%q for z in x]
        key=(D,min(x,conj(x)))
        assert key in pts and key not in targets
        wt=weights(A,x)
        if 'wt' in data:
            assert D in {-43,-31,-83} and wt[-2:]==[[0,0],[0,0]] and len(data['wt'])==q
            assert wt[:-1]==[pairs(w) for w in data['wt']]
        else:
            assert any(wt[-1])
            assert wt==[pairs(w) for w in data['weights']]
        print('  D',D,'lift',x,'first and last',wt[:2],wt[-2:],flush=True)
        targets[key]=dict(D=D,x=x,w=wt)
    assert targets.keys()==pts.keys()
    Path('logs/weights.json').write_text(json.dumps(list(targets.values())))
    print('all',len(targets),'base orbits of j-lifts and weights PASS')
if __name__=='__main__':run()
