import json,os
from pathlib import Path
from hashlib import sha256
from flint import nmod_poly,nmod_mat
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent
rankdir=here.parent/'rank79'
Z=json.loads((rankdir/'integral79.json').read_bytes())
C0=json.loads((rankdir/'centralizer317.json').read_bytes())
def poly(A,l):return nmod_poly([int(v)%l for v in A],l)
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def main():
    assert len(Z['P'])==229 and Z['P'][-1]==1 and Z['separator']==7
    answer={}
    for l in (317,65537):
        P=poly(Z['P'],l);dP=P.derivative();unit,inv,_=dP.xgcd(P)
        assert unit==1 and dP*inv%P==1
        T={n:poly(Z['T'][str(n)],l)*inv%P for n in (2,3,7)}
        ops=[(T[2]*T[2]-3)*T[3]%P,T[2]*T[7]%P,(T[2]**4-7*T[2]*T[2]+6)%P]
        traces=[int((A*dP%P)[227]) for A in ops]
        M=nmod_mat([[int(A[j]) for j in range(228)] for A in [poly([1],l)]+ops],l)
        assert M.rank()==4
        answer[str(l)]=dict(traces=traces,rank_with_identity=M.rank())
    restored=[min(x,x-65537,key=abs) for x in answer['65537']['traces']]
    assert restored==[-23,-67,-60]
    assert answer['317']['traces']==[x%317 for x in restored]
    assert C0['T317']['det']==30 and C0['T317']['det_I_minus']==137
    a=(2,2,-3);b=(-19,11,-5)
    assert sum(x*y for x,y in zip(a,restored))==sum(x*y for x,y in zip(b,restored))==0
    assert tuple(abs(x) for x in cross(a,b))==(23,67,60)
    out=dict(stage='hecke_polynomial_precheck',q=317,g=228,separator=7,correspondences=[12,14,16],single_side_degrees=[24,24,24],traces=restored,fixed_degrees=[2*(24-x) for x in restored],trace_zero_kernel=[list(a),list(b)],modular=answer,input_sha256={f:sha256((rankdir/f).read_bytes()).hexdigest() for f in ['integral79.json','centralizer317.json']})
    tmp=here/'correspondence_scalars.tmp.json'
    tmp.write_text(json.dumps(out,separators=(',',':')),encoding='ascii')
    os.replace(tmp,here/'correspondence_scalars.json')
    print(json.dumps(out['modular'],sort_keys=True),flush=True)
    print('traces',restored,'fixed degrees',out['fixed_degrees'],'kernel',out['trace_zero_kernel'],flush=True)
    print('PASS Hecke polynomial scalars',flush=True)
if __name__=='__main__':main()
