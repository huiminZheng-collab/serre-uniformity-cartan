from pathlib import Path
from flint import nmod_mat
import json,os
here=Path(__file__).resolve().parent;q=317
def get(f):return json.loads((here/f).read_bytes())
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
def mat(x):return nmod_mat(x,q)
def main():
    beta=mat(get('beta.json'));T2=mat(get('T2.json'));T3=mat(get('T3.json'));T7=mat(get('T7.json'));I=T2**0
    ops=[(T2*T2-3*I)*T3,T2*T7,T2**4-7*T2*T2+6*I]
    traces=[-23,-67,-60];kernels=[[2,2,-3],[-19,11,-5]];out={}
    for D,w in get('tangents.json').items():
        e=mat([w['tangent']]);Q=[int((e*beta*(e*A).transpose())[0,0]) for A in ops]
        rank=nmod_mat([[x%q for x in traces],Q],q).rank();assert rank==2
        qz=[sum(a*x for a,x in zip(k,Q))%q for k in kernels]
        out[D]=dict(Q=Q,rank_trace_Q=rank,Q_Z=qz)
        print(D,'Q',Q,'rank',rank,'Q_Z',qz,flush=True)
    assert len(out)==7
    save('quadratic.json',out);save('stage_quadratic.json',dict(stage='quadratic_terms',centers=7,nondegenerate=True))
    print('PASS seven trace/Q planes',flush=True)
if __name__=='__main__':main()
