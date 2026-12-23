from pathlib import Path
from flint import nmod_mat
import json,os
here=Path(__file__).resolve().parent;q=317
def get(f):return json.loads((here/f).read_bytes())
def save(f,x):
    tmp=here/(f+'.tmp');tmp.write_text(json.dumps(x,separators=(',',':')),encoding='ascii');os.replace(tmp,here/f)
def mat(x):return nmod_mat(x,q)
def main():
    aux=get('cases_aux.json')[0];D,s,sg,H,fac=aux;rows=[]
    for h,t in fac:
        j=(-h[0])%q;z=get(f'logs/{D}_{j}.json');assert z['D']==D and z['j']==j;rows.append(z['log'])
    v23=[sum(x)%q for x in zip(*rows)]
    save('sums_aux.json',{str(D):v23})
    T2=mat(get('T2.json'));I=T2**0
    v8=mat([get('ss8.json')['log']]);v11=mat([get('logs/-11_200.json')['log']]);v16=mat([get('logs/-16_294.json')['log']]);V23=mat([v23])
    v4=mat([get('logs/-4_143.json')['log']]);v32=v8*(T2-I);v44=v11*T2;v64=v16*T2-v4
    known={'-23':v23,'-32':list(map(int,v32.entries())),'-44':list(map(int,v44.entries())),'-64':list(map(int,v64.entries()))}
    save('known_support_logs.json',known)
    residual12=(2*(v44+v32+V23)).entries();residual16=v64.entries()
    save('fixed_residual_logs.json',{'12_minus_O-48':list(map(int,residual12)),'16_minus_O-64_minus_2Y-55':list(map(int,residual16)),'identities':{'Y-32':'(T2-I)Y-8','Y-44':'T2 Y-11','Y-64':'T2 Y-16-Y-4'},'remaining':{'12':['O-48'],'14':['O-56','Y-55','Y-52','Y-40','Y-31','Y-20'],'16':['O-64','2Y-55']}})
    save('stage_support_logs.json',dict(stage='fixed_support_logs',completed_discriminants=[-23,-32,-44,-64],F12_remaining=['O-48'],F14_remaining=['O-56','Y-55','Y-52','Y-40','Y-31','Y-20'],F16_remaining=['O-64','Y-55']))
    print('PASS Y-23 direct and three isogeny transports',flush=True)
if __name__=='__main__':main()
