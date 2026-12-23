from pathlib import Path
from hashlib import sha256
from flint import nmod_mat
import json,os
if not __debug__:raise RuntimeError('enable assertions')
here=Path(__file__).resolve().parent;q=317;g=228
def get(f):return json.loads((here/f).read_bytes())
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
def mat(x):return nmod_mat(x,q)
def main():
    basis=get('basis.json');C=mat(basis['C']);assert C.nrows()==266 and C.ncols()==g and C.rank()==g
    assert mat(basis['A']).rank()==38 and get('stage_curve.json')['last_pivot']==228
    T=mat(get('T7.json'));P=T.charpoly();assert P.gcd(P.derivative())==1
    integral=json.loads((here.parent/'rank79'/'integral79.json').read_bytes())
    assert list(map(int,P.coeffs()))==[x%q for x in integral['P']]
    Tq=mat(get('T317.json'));assert int(Tq.det())==30 and int((Tq**0-Tq).det())==137
    ranks=get('stage_log_ranks.json');assert ranks['ranks']=={'-4':228,'-11':228,'-16':228,'-67':228}
    assert get('stage_beta.json')['accepted_for_closure'] is False
    assert get('stage_log48.json')['complete'] is False and get('stage_axis48.json')['complete'] is True
    assert get('closed48_failure.json')['failure_layer']=='coordinates'
    assert get('closed48_certificate.json')['complete'] is True and get('closed48_replay_verified.json')['complete'] is True
    assert get('first48_failure.json')['failure_layer']=='formal_group_constant_jet_and_tangent_coordinates'
    beta=mat(get('beta.json'));assert beta.rank()==g and int(beta.det())==176 and beta==beta.transpose()
    for n in (2,3,7,317):
        A=mat(get(f'T{n}.json'));assert A*beta==beta*A.transpose()
    assert len(get('tangents.json'))==7 and len(get('scales.json'))==7
    assert get('stage_scales.json')['coordinates_checked']==1596
    assert get('stage_scales.json')['pivots']['-19']==1
    quad=get('quadratic.json');assert len(quad)==7 and all(x['rank_trace_Q']==2 for x in quad.values())
    assert len(get('center_terms.json'))==7
    fixed=get('fixed_divisors.json');assert [fixed[str(n)]['fixed_degree'] for n in (12,14,16)]==[94,182,168]
    assert fixed['16']['cusp_degree']==78
    residual=get('fixed_residual_logs.json')
    assert residual['remaining']['12']==['O-48'] and residual['remaining']['16']==['O-64','2Y-55']
    support=get('support_packets.json');assert support['-31']['q_factor_degrees']==[[3,1]] and support['-44']['q_factor_degrees']==[[3,1]]
    completed=['curve_basis','hecke_bridge','jmap','seven_marked_centers','seven_differential_scales','ordinary_and_supersingular_logs','height_matrix','quadratic_terms','center_height_terms','partial_fixed_support_logs']
    blockers=['F12 third-kind interpolation still needs a validated cubic Y-44 projective point','O-56,Y-55,Y-52,Y-40,Y-31,Y-20 for F14','O-64,Y-55 for F16','third-kind differentials including the 2C cusp residues in F16','H_Z,L_Z and seven 3x3 determinants']
    completed=[x for x in completed if x not in ('height_matrix','quadratic_terms','center_height_terms','O-48_axis_and_projective_points')]+['O-48_certificate_and_replay','F12_logarithm']
    status=dict(stage='partial_foundation',q=317,p=79,g=228,global_classification_proved=False,seven_disc_uniqueness_proved=False,completed=completed,provisional=['beta.json','quadratic.json','center_terms.json'],beta_normalization='pending_independent_verification',blockers=blockers,special_depth={"-4":2},O48_log_complete=True,F12_log_complete=True,height_direct_samples_verified=52,height_determinant=176,vertical_factor=89,T317_determinant=30,T317_det_I_minus=137)
    save('final_status.json',status)
    names=['basis.json','T2.json','T3.json','T7.json','T317.json','hecke_bridge.json','j0.json','tangents.json','scales.json','sums.json','beta.json','quadratic.json','center_terms.json','fixed_divisors.json','support_packets.json','known_support_logs.json','fixed_residual_logs.json','stage_axis48.json','stage_log48.json','orbit48.json','closed48_certificate.json','closed48_replay_verified.json','vF12.json','closed32_transport_mismatch.json','closed48_failure.json','first48_failure.json','height_audit.json','final_status.json']
    manifest={f:sha256((here/f).read_bytes()).hexdigest() for f in names}
    manifest['upstream_integral79.json']=sha256((here.parent/'rank79'/'integral79.json').read_bytes()).hexdigest()
    manifest['upstream_final_points.json']=sha256((here.parent/'local79'/'final_points.json').read_bytes()).hexdigest()
    save('manifest.json',manifest)
    print('PASS runnable 79 foundation; full fixed terms and seven-disc closure remain pending',flush=True)
if __name__=='__main__':main()
