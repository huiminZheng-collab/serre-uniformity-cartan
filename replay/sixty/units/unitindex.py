"""Small certificates for the real cyclotomic unit index. Standard Python only."""
import math, json, hashlib
from pathlib import Path
assert __debug__
root=Path(__file__).resolve().parent
def prime(n): return n>1 and all(n%i for i in range(2,1+math.isqrt(n)))
def det_p(A,p):
    d=len(A);v=1
    for c in range(d):
        i=next((i for i in range(c,d) if A[i][c]),None)
        if i is None:return 0
        if i!=c:A[i],A[c]=A[c],A[i];v=-v
        v=v*A[c][c]%p
        inv=pow(A[c][c],p-2,p)
        R=A[c]
        for i in range(c+1,d):
            B=A[i]
            t=B[c]*inv%p
            if t: B[c+1:]=[(x-t*y)%p for x,y in zip(B[c+1:],R[c+1:])]
    return v
def certify(p):
    d=(p-1)//2
    def tag(a):return min(a%p,-a%p)
    r=next(r for r in range(2,p) if len({tag(pow(r,i,p)) for i in range(d)})==d)
    for t in range(2,4002,2):
        q=p*t+1
        if not prime(q):continue
        z=next(w for u in range(2,q) if (w:=pow(u,t,q))!=1)
        assert pow(z,p,q)==1
        table={pow(z,k,q):k for k in range(p)}
        # Row j is the split place zeta -> z^(r^j); column i is eta_(r^i) / eta_1.
        E=[(2-pow(z,pow(r,k,p),q)-pow(z,-pow(r,k,p),q))%q for k in range(d)]
        assert all(E) and len(set(E))==d
        a=[table[pow(x,t,q)] for x in E]
        # Shortcut reject bad places. No Fourier assumption is used by check below.
        h=[sum(v*pow(r,2*i*k,p) for i,v in enumerate(a))%p for k in range(1,d)]
        if not all(h):continue
        M=[[(a[(i+j)%d]-a[j])%p for i in range(1,d)] for j in range(d)]
        assert all(sum(line)%p==0 for line in zip(*M))
        # Check the entries via direct geometric-series ratios, no table of eta logarithms.
        for j,row in enumerate(M[:-1]):
            x=pow(z,pow(r,j,p),q)
            denom=pow((1-x)*(1-pow(x,-1,q)),-1,q)
            for i,w in enumerate(row,1):
                y=pow(x,tag(pow(r,i,p)),q)
                assert pow((1-y)*(1-pow(y,-1,q))*denom,t,q)==pow(z,w,q)
        delta=det_p(M[:-1],p)
        assert delta
        return dict(p=p,r=r,q=q,z=z,size=d-1,det=delta)
    raise ValueError(p)
if __name__=='__main__':
    cert=[certify(p) for p in range(38,367) if prime(p)]
    assert len(cert)==60
    for d in cert:print(*d.values())
    dest=root/'certificate.json'
    raw=(json.dumps(cert,ensure_ascii=False,indent=1)+'\n').encode('utf8')
    if dest.exists():assert dest.read_bytes()==raw
    else:
        with dest.open('xb') as f:f.write(raw)
    print('PASS',len(cert),'single place determinants. max q =',max(d['q'] for d in cert))
    print('sha256',hashlib.sha256(raw).hexdigest())
