from part import *
from join79 import center_log
from core import source
import support20
def h16():
    y=read('../agent79/Y55_certificate.json')
    oc=support20.certificate()
    assert y['complete'] and y['cartier_all'] and y['scale_all'] and len(y['records'])==2
    assert [r['P'] for r in y['records']]==[r['P'] for r in read('../agent79/points55.json')['records']]
    put('Y55_certificate.json',y)
    assert '317 q prime to #J(F_q) True' in (a.parent/'rank79/aux317.out').read_text('utf8')
    T=mat(source('T2.json'))
    I=T**0
    A=T**4-7*T**2+6*I
    assert sum(int(A[i,i]) for i in range(228))%q==(-60)%q
    y64=vec(mat([center_log('-16')])*T-mat([center_log('-4')]))
    assert y64==source('transport_verified.json')['Y64']
    vf=mat([oc['v']])+2*mat([y['v']])+mat([y64])
    assert len(vec(vf))==228
    put('vF16.json',dict(complete=True,vF16=vec(vf),fixed_cusp_degree=78,fixed_cusp_log=0))
    beta=mat(source('beta.json'))
    B=I-mat(source('T317.json'))
    assert int(B.det())==137
    ref=read('f12_results.json')['results']
    ans={}
    for D,nu in read('nu16.json').items():
        t=mat([source('tangents.json')[D]['tangent']])
        v=mat([center_log(D)])
        Q=int((t*beta*(t*A).transpose())[0,0])
        assert ref[D]['Q'][2]==Q
        center=-2*v*A
        x=B.transpose().solve((center+vf).transpose())
        fixed=B.transpose().solve(vf.transpose())
        H=int((t*beta*x)[0,0])
        hf=int((t*beta*fixed)[0,0])
        hc=(H-hf)%q
        assert hc==ref[D]['center_heights'][2]

        nu16=nu['nu_16']; ell=(nu16-H)%q
        ans[D]=dict(nu_16=nu16,H_16=H,center_height_16=hc,fixed_height_16=hf,L_16=ell,Q=Q)
        note(D,nu16,hc,hf,H,ell,Q)
    put('f16_results.json',dict(stage='F16_third_kind_and_height',complete=True,results=ans,
        fixed_cusp_degree=78,fixed_cusp_log_included=True))
if __name__=='__main__':h16()
