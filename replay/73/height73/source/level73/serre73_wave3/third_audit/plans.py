"""Cusp data for third-kind forms on X_ns^+(73), using wave 2 Eisenstein product basis."""
import sys,json,os,time
from pathlib import Path
here3=Path(__file__).resolve().parent
base2=here3.parents[1]/'serre73_wave2'
sys.path.insert(0,str(base2/'curve'))
from forms import base,po,mat,piv,jets,q,p,g,read,h,c,vec,table,kernel
from array import array
from time import monotonic
from collections import defaultdict
timer=monotonic()
def note(*t):print(round(monotonic()-timer,2),*t,flush=True)
def load(f):return json.loads((here3/f).read_bytes())
def save(f,v):(here3/f).write_text(json.dumps(v,separators=(',',':')),encoding='ascii')
def aux(f):return json.loads((base2/f).read_bytes())
degree={2:3,5:6,13:14,20:36}
def plan():
    z=defaultdict(list)
    for n,d in degree.items():
        for m,sg in ([(20,1),(5,-1)] if n==20 else [(n,1)]):
            for a in range(1,m+1):
                if m%a:continue
                e=m//a
                b=a*pow(e,-1,p)%p
                b=min(b,p-b)
                K=(840+d)//a
                z[b].append((n,a,e,sg,K))
    return z
def lengths():
    Z=plan()
    return {b:1+max((8 if b==36 else 6)*q,*( [e*K for n,a,e,sg,K in Z[b]]+[0])) for b in range(1,37)}
def generate(b):
    L=lengths()[b]
    f=here3/f'cusp{b}.bin'
    if f.is_file() and f.stat().st_size==456*L:return b,L,'prior'
    F=base(b,L)
    assert len(F)==h
    assert sys.byteorder=='little'
    tmp=here3/f'cusp{b}.tmp'
    with tmp.open('wb') as fd:
        for v in F:
            u=array('H',map(int,v.coeffs()))
            u.extend([0]*(L-len(u)))
            u.tofile(fd)
    assert tmp.stat().st_size==456*L
    os.replace(tmp,f)
    return b,L,'written'
def get(b,N=None):
    f=here3/f'cusp{b}.bin'
    L=f.stat().st_size//456
    assert L*456==f.stat().st_size
    if N is None:N=L
    assert N<=L
    buf=array('H')
    with f.open('rb') as fd:buf.fromfile(fd,h*L)
    return [po(list(buf[i*L:i*L+N])) for i in range(h)]
if __name__=='__main__':
    save('plans.json',lengths())
    note(lengths())
    from concurrent.futures import ProcessPoolExecutor,as_completed
    todo=[2,36,1]+sorted(set(lengths())-{2,36,1},key=lambda b:-lengths()[b])
    with ProcessPoolExecutor(2) as pool:
        jobs=[pool.submit(generate,b) for b in todo]
        for j in as_completed(jobs):note(*j.result())
    note('PASS')
