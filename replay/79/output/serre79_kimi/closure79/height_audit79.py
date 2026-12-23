from pathlib import Path
import json,os
import beta79 as data
here=Path(__file__).resolve().parent
external=here.parent/'height79'
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
report={'theorem_1_3b':{'g1':'(b-1)+1/(p-1)','pure_vertical':'b=1 contributes 1/(p-1); no horizontal isogeny intersection'},'comparison':{},'accepted_for_closure':False}
for a,b in ((4,11),(4,67),(11,67)):
    path=external/f'h{a}_{b}.json'
    if not path.exists():continue
    z=json.loads(path.read_bytes());rows=[]
    horizontal={}
    for line in (here/f'h{a}_{b}.out').read_text().splitlines():
        n,x,y,w,h=map(int,line.split());horizontal[n]=h
    for n0,vals in z['rows'].items():
        n=int(n0);x,y,w=vals;direct=(x-2*y+w)%317;brandt=data.vertical(a,b,n);hor=horizontal[n];total=(hor+brandt)%317
        rows.append(dict(n=n,direct_values=vals,direct_combination=direct,horizontal_combination=hor,brandt_combination=brandt,total_combination=total,difference=(direct-total)%317))
    report['comparison'][f'{a}_{b}']=rows
report['conclusion']='The saved beta remains provisional pending the independent full-matrix reconstruction. The available direct samples are compared against horizontal plus Brandt, including valuation-one terms; earlier output that omitted the horizontal combination was superseded.'
save('height_audit.json',report)
stage=data.get(here/'stage_beta.json');stage.update(status='pending_independent_normalization',accepted_for_closure=False,reason='Direct Jaswal Theorem 1.3 totals differ from horizontal+Brandt totals; see height_audit.json')
save('stage_beta.json',stage)
for name in ('stage_quadratic.json','stage_center_terms.json'):
    z=data.get(here/name);z.update(status='provisional_pending_beta_normalization',accepted_for_closure=False);save(name,z)
final=data.get(here/'final_status.json')
for key in ('height_matrix','quadratic_terms','center_height_terms'):
    if key in final.get('completed',[]):final['completed'].remove(key)
final['provisional']=['beta.json','quadratic.json','center_terms.json']
final['beta_normalization']='pending_independent_verification'
final['global_classification_proved']=False;final['seven_disc_uniqueness_proved']=False
save('final_status.json',final)
print('PASS beta provisional; direct versus horizontal+Brandt comparisons saved',flush=True)
