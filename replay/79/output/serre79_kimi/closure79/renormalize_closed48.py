from closed_log48 import *
def get(f):return json.loads((root/f).read_bytes())
def main():
    z0,z1=get('closed48_open_roots.json');lookup={tuple(r['J']):r for r in z1['rows']};T317=np.asarray(read(root/'T317.json'),dtype=np.int64)
    records=[];passed=True
    for r in z0['rows']:
        s=lookup[tuple(r['J'])];assert conj_point(s['P'])==r['P']
        for field in ('tan','log','cartier'):
            assert np.array_equal(np.asarray(r[field]),-np.asarray(conj_point(s[field]))%q)
        tan=(np.asarray(r['tan'])-np.asarray(conj_point(s['tan'])))%q
        log=(np.asarray(r['log'])-np.asarray(conj_point(s['log'])))%q
        car=(np.asarray(r['cartier'])-np.asarray(conj_point(s['cartier'])))%q
        tan[:,1]=0;log[:,1]=0;car[:,1]=0
        ok=np.array_equal((tan[:,0]@T317)%q,car[:,0]) and np.array_equal((-tan[:,1]@T317)%q,car[:,1])
        Rj=read(root/'j0.json');pivot=next(i for i,z in enumerate(r['P']) if any(z))
        rho0,pred0=geometric_scale.chart(Rj,{tuple(map(tuple,r['P'])):z0['j']},pivot)
        rho1,pred1=geometric_scale.chart(Rj,{tuple(map(tuple,s['P'])):z1['j']},pivot)
        geo=np.stack(pred0,axis=2)[0]
        scale_ok=np.array_equal(np.asarray(r['tan']),geo) and np.array_equal(tan[:,0],2*geo[:,0]%q) and not tan[:,1].any();passed=passed and ok and scale_ok
        records.append(dict(J=r['J'],P=r['P'],conjugateP=s['P'],tan=tan.tolist(),log=log.tolist(),cartier=car.tolist(),cartier_trace_pass=bool(ok),scale_trace_pass=bool(scale_ok)))
    v=np.sum(np.asarray([r['log'] for r in records],dtype=np.int64),axis=0)%q
    assert not np.any(v[:,1])
    out=dict(D=-48,closed_points=len(records),complete=passed,cartier_all=all(r['cartier_trace_pass'] for r in records),scale_all=all(r['scale_trace_pass'] for r in records),records=records,v=v.tolist(),semilinear_rule='P conjugate; tan/log/Cartier negative conjugate before trace')
    save('closed48_certificate.json',out);save('stage_closed48.json',dict(stage='closed_outer_logarithm',D=-48,complete=passed,orbits=39,cartier=out['cartier_all'],scale=out['scale_all'],seed=0))
    print('CLOSED48 renormalized',passed,'cartier',out['cartier_all'],'scale',out['scale_all'],'trace prefix',v[:10,0].tolist(),flush=True)
if __name__=='__main__':main()
