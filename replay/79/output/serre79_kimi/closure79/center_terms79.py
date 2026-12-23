from pathlib import Path
from flint import nmod_mat
import json,os
here=Path(__file__).resolve().parent;q=317
def get(f):return json.loads((here/f).read_bytes())
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
def mat(x):return nmod_mat(x,q)
def main():
    beta=mat(get('beta.json'));T2=mat(get('T2.json'));T3=mat(get('T3.json'));T7=mat(get('T7.json'));I=T2**0;Tq=mat(get('T317.json'))
    ops=[(T2*T2-3*I)*T3,T2*T7,T2**4-7*T2*T2+6*I]
    kernels=[[2,2,-3],[-19,11,-5]];out={}
    for D,w in get('tangents.json').items():
        D0=int(D);j=w['j']
        z=get(f'logs/{D0}_{j}.json') if D0 in (-4,-11,-16,-67) else get(f'ss{-D0}.json')
        v=mat([z['log']]);e=mat([w['tangent']]);R=e*beta*(I-Tq).inv().transpose()
        Q=[int((e*beta*(e*A).transpose())[0,0]) for A in ops]
        rows=[]
        for kernel in kernels:
            Z=sum((a*A for a,A in zip(kernel,ops)),I*0)
            Rcenter=-2*R*Z.transpose();center=int((Rcenter*v.transpose())[0,0])
            qz=sum(a*x for a,x in zip(kernel,Q))%q
            rows.append(dict(kernel=kernel,Q_Z=qz,center_term=center))
        out[D]=dict(Q=Q,kernels=rows)
        print(D,'Q',Q,'terms',[(r['Q_Z'],r['center_term']) for r in rows],flush=True)
    assert len(out)==7;save('center_terms.json',out)
    save('stage_center_terms.json',dict(stage='center_height_terms',count=7,fixed_logarithms_complete=False))
    print('PASS seven center contributions; fixed support logarithms pending',flush=True)
if __name__=='__main__':main()
