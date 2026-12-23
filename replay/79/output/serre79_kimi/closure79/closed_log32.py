from closed_log48 import *
from axis79 import det,normJ,mm,split_torsion
D=-32
def get(f):return json.loads((root/f).read_bytes())
def inv2(M):return tuple(int(x*pow(det(M),-1,p)%p) for x in (M[3],-M[1],-M[2],M[0]))
def main():
    h,m=factor_for(D)[0];assert m==1
    K,R,j,delta,U,V,ep,info,mat=setup(D,h,0,4)
    F=mat(lambda P:tuple(x.frobenius(2) for x in P));Finv=inv2(F)
    for kind,marks in info['marks'].items():
        for J in marks:assert normJ(mm(mm(F,J),Finv))==J
    packet=root_data(D,h);K4=fq_default_ctx(q,4,'z',fq_type='FQ_NMOD');R4=fq_default_poly_ctx(K4)
    j4=K4(packet['j'][0])+K4(3).sqrt()*packet['j'][1];delta4=K4.one();k4=j4/(j4-1728);A4,B4=-3*k4*delta4**2,-2*k4*delta4**3
    U4,V4,ep4,mat4=split_torsion(K4,A4,B4,20261222-D)
    z0=open_compute((K4,R4,j4,delta4,U4,V4,ep4,info)[:8],False,D)
    jc=j4.frobenius();dc=delta4.frobenius();Uc=tuple(x.frobenius() for x in U4);Vc=tuple(x.frobenius() for x in V4)
    z1=open_compute((K4,R4,jc,dc,Uc,Vc,ep4,info)[:8],True,D)
    lookup={tuple(r['J']):r for r in z1['rows']};T317=np.asarray(read(root/'T317.json'),dtype=np.int64);records=[];passed=True
    for r in z0['rows']:
        s=lookup[tuple(r['J'])];assert conj_point(s['P'])==r['P']
        for field in ('tan','log','cartier'):assert np.array_equal(np.asarray(r[field]),-np.asarray(conj_point(s[field]))%q)
        tan=(np.asarray(r['tan'])-np.asarray(conj_point(s['tan'])))%q;log=(np.asarray(r['log'])-np.asarray(conj_point(s['log'])))%q;car=(np.asarray(r['cartier'])-np.asarray(conj_point(s['cartier'])))%q
        tan[:,1]=0;log[:,1]=0;car[:,1]=0
        ok=np.array_equal((tan[:,0]@T317)%q,car[:,0]) and np.array_equal((-tan[:,1]@T317)%q,car[:,1])
        Rj=read(root/'j0.json');pivot=next(i for i,z in enumerate(r['P']) if any(z))
        rho0,pred0=geometric_scale.chart(Rj,{tuple(map(tuple,r['P'])):z0['j']},pivot)
        rho1,pred1=geometric_scale.chart(Rj,{tuple(map(tuple,s['P'])):z1['j']},pivot)
        geo=np.stack(pred0,axis=2)[0];scale_ok=np.array_equal(np.asarray(r['tan']),geo) and np.array_equal(tan[:,0],2*geo[:,0]%q) and not tan[:,1].any()
        passed=passed and ok and scale_ok
        records.append(dict(type=r['type'],J=r['J'],P=r['P'],conjugateP=s['P'],tan=tan.tolist(),log=log.tolist(),cartier=car.tolist(),cartier_trace_pass=bool(ok),scale_trace_pass=bool(scale_ok)))
    v=np.sum(np.asarray([r['log'] for r in records if r['type']=='Y'],dtype=np.int64),axis=0)%q
    expected=np.asarray(get('transport_verified.json')['Y32'],dtype=np.int64)
    save('closed32_transport_mismatch.json',dict(direct=v.tolist(),expected=expected.tolist(),difference=(v[:,0]-expected).tolist(),imaginary_nonzero=int(np.count_nonzero(v[:,1]))))
    assert np.array_equal(v[:,0],expected) and not v[:,1].any()
    out=dict(D=-32,closed_points=len(records),complete=passed,cartier_all=all(r['cartier_trace_pass'] for r in records),scale_all=all(r['scale_trace_pass'] for r in records),records=records,v=v.tolist(),transport_match=True)
    save('closed32_certificate.json',out);save('stage_closed32.json',dict(stage='closed_inner_logarithm',D=-32,complete=passed,cartier=out['cartier_all'],scale=out['scale_all'],transport_match=True))
    print('CLOSED32',passed,flush=True)
if __name__=='__main__':main()
