import sys,json,os,time
from pathlib import Path
from array import array
from collections import defaultdict
from forms79 import base,po,mat,piv,jets,q,p,g,read,h,c,vec,table,kernel,mdeg
here=Path(__file__).resolve().parent
start=time.monotonic()
def note(*t):print(round(time.monotonic()-start,2),*t,flush=True)
def load(f):return json.loads((here/f).read_bytes())
def save(f,v):
    tmp=here/(str(f)+'.tmp')
    tmp.write_text(json.dumps(v,separators=(',',':')),encoding='ascii')
    os.replace(tmp,here/f)
degree={12:24,14:24,16:24}
def jobs():
    z=defaultdict(list)
    for n,d in degree.items():
        terms={12:[(12,1),(3,-1)],14:[(14,1)],16:[(16,1),(4,-1)]}[n]
        for m,sg in terms:
            for a in range(1,m+1):
                if m%a:continue
                e=m//a;b=min(a*pow(e,-1,p)%p,(-a*pow(e,-1,p))%p)
                K=(2*mdeg+d)//a
                z[b].append((n,a,e,sg,K))
    return z
def lengths():
    Z=jobs()
    return {b:1+max(6*q,*([e*K for n,a,e,sg,K in Z[b]]+[0])) for b in range(1,c+1)}
def generate(b,N):
    f=here/f'cusp{b}.bin'
    if f.is_file() and f.stat().st_size>=2*h*N:return b,N,'prior'
    F=base(b,N);assert len(F)==h and sys.byteorder=='little'
    tmp=here/f'cusp{b}.tmp'
    with tmp.open('wb') as fd:
        for v in F:
            u=array('H',map(int,v.coeffs()));u.extend([0]*(N-len(u)));u.tofile(fd)
    assert tmp.stat().st_size==2*h*N
    os.replace(tmp,f)
    return b,N,'written'
def get(b,N=None):
    L=lengths()[b] if N is None else N
    generate(b,L)
    f=here/f'cusp{b}.bin';size=f.stat().st_size
    assert size%(2*h)==0 and size//(2*h)>=L
    full=size//(2*h);buf=array('H')
    with f.open('rb') as fd:buf.fromfile(fd,h*full)
    return [po(list(buf[i*full:i*full+L])) for i in range(h)]
if __name__=='__main__':
    save('plans.json',lengths());note(lengths())
    todo=[2,39,1]+sorted(set(lengths())-{2,39,1},key=lambda b:-lengths()[b])
    for b in todo:note(*generate(b))
    note('PASS')
