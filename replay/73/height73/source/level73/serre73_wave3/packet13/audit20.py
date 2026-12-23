"""Check C20 traces at q=293 by repeated prime steps, and the 877-term witnesses."""
from pathlib import Path
import sys
from functools import lru_cache
work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parent/'third_audit'))
from source73 import *
from transport import combine
if not __debug__:raise RuntimeError('assertions required')
def label(t):return min(t%p,-t%p)
@lru_cache(None)
def path(b,k,walk):
    if not walk:return {(b,k):1}
    l=walk[0];tail=walk[1:]
    out=defaultdict(int,path(label(b*pow(l,-1,p)),k*l,tail))
    if not k%l:
        for r,w in path(label(b*l),k//l,tail).items():out[r]+=l*w
    return dict(out)
def maps():
    ans=[]
    for k in range(877):
        c=defaultdict(int,path(1,k,(2,2,5)))
        for r,w in path(1,k,(5,)).items():c[r]-=3*w
        c={r:w for r,w in c.items() if w}
        # Cyclic subgroups form a positive correspondence, but primitive
        # root sums at even e may have negative weights on Tate coefficients.
        assert list(sorted(c.items()))==sorted((r,w) for r,w in (
            (s,l-3*path(1,k,(5,)).get(s,0)) for s,l in path(1,k,(5,2,2)).items()) if w)
        ans.append(c)
    assert sum(ans[0].values())==36
    return ans
def main():
    paths=maps()
    need=defaultdict(int)
    for h in paths:
        for b,i in h:need[b]=max(need[b],i+1)
    print("C20 rows by T2*T2*T5 - 3*T5. Needed jets",dict(need),flush=True)
    eta=load('eta_raw.json');P=load('pairs.json');witness=load('eta_certificate.json')
    corrections=load('eta_correction.json')
    traces=load('eta_trace.json');values=load('image_results.json')
    raw={D:{} for D in eta};normal={D:{} for D in eta}
    for b,N in need.items():
        F=get(b,N)
        assert len(F)==228
        for D,s in eta.items():
            raw[D][b]=combine(s['u'],F,P,N).mul_low(lin(s['s'],F).inverse_series_trunc(N),N)
            col=vec(C*mat([corrections[D]]).transpose())
            normal[D][b]=raw[D][b]+lin(col,F)
    F=get(1,877)
    B=[F[i].mul_low(F[j],877) for i,j in P]
    A2=mat(read('T2.json'));A5=mat(read('T5.json'))
    op=(A2*A2-3*(A2**0))*A5
    for D in eta:
        def walk(z):
            return [sum(w*int(z[D][b][k]) for (b,k),w in h.items())%q for h in paths]
        r=walk(raw)
        assert traces[D]['20']==r
        t=walk(normal)
        col=vec(C*op*mat([corrections[D]]).transpose())
        assert po(t)==po(r)+lin(col,F)
        cert=witness[D]['20']
        x,W=cert['lambda_coeff'],cert['image_coeff']
        assert len(W)==len(B)==648 and 1<=len(x)<=228
        y=all_y[D]['point']
        assert dot(x,y)==1
        assert lin(x,F).mul_low(po(r),877)==lin(W,B)
        raw_value=dot(W,[y[i]*y[j]%q for i,j in P])
        val=(raw_value+dot(col,y))*values[D]['rho']%q
        assert raw_value==cert['raw'] and val==values[D]['image'][-1]
        print('D',D,'all 877 raw + corrected coefficients and pole clearing PASS, normalized image / dj',val,flush=True)
if __name__=='__main__':main()
