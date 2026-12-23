from part import *
from jets import expand
from solver import solve_support
from join79 import trace_series, TERMS, center_log
from core import source, rows, solve, left, kernel, C, dot
def small(name):
    obj=read(name+'.json') if name=='O8' else read('../agent79/O16_points.json')
    pts=[]
    if name=='O8':
        for rec in obj['records']:
            pt=Point(closed_row(rec['P']),name)
            assert pt.d==rec['degree']
            pts.append(pt)
    else:
        from flint import fq_default_ctx, fmpz_mod_poly_ctx
        K=fq_default_ctx(q,20,'z',modulus=fmpz_mod_poly_ctx(q)(obj['field_modulus']),fq_type='FQ_NMOD')
        pts=[support20.Point20(K,r['P'],m.P,m.T) for r in obj['records']]
        for pt in pts:pt.name=name
    assert sum(z.d for z in pts)==40 and mat([r for z in pts for r in z.ev(z.r)]).rank()==40
    raw=solve_support(pts,{name:1},222179)
    assert raw['degree']==raw['support_degree']==40
    put(name+'/raw.json',raw)
    expand(name,raw)
if __name__=='__main__':
    m.setup(cubic=True,verify_base=False)
    small(sys.argv[1])
