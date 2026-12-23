"""Use after third_kind79/core.setup(): mixed-degree support adapter for O_-64."""
from pathlib import Path
from flint import fq_default_ctx, fmpz_mod_poly_ctx, nmod_mat
import json
q=317
def certificate():
    h=json.loads(Path(__file__).with_name('O64_certificate.json').read_bytes())
    assert h['complete'] and h['cartier_all'] and h['scale_all']
    assert h['closed_points']==len(h['records'])==4
    assert h['geometric_degree']==sum(a['degree'] for a in h['records'])==80
    return h
class Point20:
    def __init__(self,K,x,pairs,triples):
        self.r=[K(a) for a in x]
        self.name='O-64';self.d=20;self.h=0
        assert self.r[0]==1 and len(self.r)==266
        self.v2=[self.r[a]*self.r[b] for a,b in pairs]
        self.v3=[self.r[a]*self.v2[b] for a,b in triples]
    def ev(self,v):
        return [list(map(int,a)) for a in zip(*(z.to_list() for z in v),strict=True)]
def support(pairs,triples):
    H=certificate()
    K=fq_default_ctx(q,20,'z',modulus=fmpz_mod_poly_ctx(q)(H['field_modulus']),fq_type='FQ_NMOD')
    return [Point20(K,entry['P'],pairs,triples) for entry in H['records']]
if __name__=='__main__':
    root=Path(__file__).resolve().parents[2]/'serre79_kimi/closure79'
    points=support(*json.loads((root/'powers.json').read_bytes()))
    rows=nmod_mat([r for pt in points for r in pt.ev(pt.r)],q)
    assert (rows.nrows(),rows.ncols(),rows.rank())==(80,266,80)
    print('PASS rank 80 of O64 evaluation in degree 20 on 266 sections')

