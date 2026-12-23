from pathlib import Path
import sys,hashlib,json
home=Path(__file__).resolve().parent
top=home.parents[1]
a=top/'serre79_kimi/third_kind79'
o=top/'codex_1652/agent79'
sys.path[:0]=[str(o),str(a)]
import core as m
m.work=home
def cusp(b,n):
    F=m.cached(a/'cusps'/f'cusp{b}.bin',n)
    assert F is not None and [int(f[0]) for f in F]==m.A[b-1]
    return F
m.cusp=cusp
def read(name):
    p=home/name
    return m.get(p if p.is_file() else a/name)
m.load=read
from core import put, note, q, c, lin, mat, vec, po
import support20
from fixed import Point,closed_row,bar
def points55():
    data=read('../agent79/points55.json')
    pts=[]
    for r in data['records']:
        x=closed_row(r['P'])
        assert bar(x)!=x and (not pts or (pts[0].r!=x and pts[0].r!=bar(x)))
        if 'conjugateP' in r: assert bar(x)==closed_row(r['conjugateP'])
        pts.append(Point(x,'Y55'))
    assert len(pts)==2
    return pts

def run(name,expand):
    from solver import solve_support
    m.setup(cubic=True,verify_base=False)
    if name=='O64':
        assert hashlib.sha256((o/'O64_certificate.json').read_bytes()).hexdigest()=='0dba0c1c78c7dddff985bd3dbaee013ea3f7ae0e62bd68dc39ffab2bd99539e1'
        pts=support20.support(m.P,m.T)
        weights={'O-64':1}
    else:
        pts=points55()
        weights={'Y55':1}
    assert mat([v for pt in pts for v in pt.ev(pt.r)]).rank()==sum(pt.d for pt in pts)
    raw=solve_support(pts,weights,221279+int(name[1:]))
    put(name+'/raw.json',raw)
    expand(name,raw)
