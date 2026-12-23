"""Mod-317 rank tests for C2 or C4, C12, C16 on level 79."""
from centers import *
from math import gcd
from itertools import combinations

def sums(packet):
    assert packet['complete']
    assert [sum(x['log'][i] for x in packet['records'])%q for i in range(228)]==packet['v']
    return mat([packet['v']])

def fixed():
    logs=read('O8.json')
    v8=[sum(x['degree']*x['log'][i][0] for x in logs['records'])%q for i in range(228)]
    assert v8==logs['v']
    o16=read('../agent79/O16_certificate.json')
    assert [x['P'] for x in o16['records']]==[x['P'] for x in read('../agent79/O16_points.json')['records']]
    vor=sums(o16)
    y55=sums(read('../agent79/Y55_certificate.json'))
    v64=sums(support20.certificate())
    yl=lambda D:mat([center_log(str(D))])
    v2=mat([v8])+yl(-8)+yl(-4)
    v4=vor+yl(-16)
    v12=mat([source('vF12.json')['vF12']])
    v16=v64+2*y55+yl(-16)*operator(2)-yl(-4)
    assert vec(v16)==read('vF16.json')['vF16']
    return {2:v2,4:v4,12:v12,16:v16}

def cross(u,v):return [u[i]*v[j]-u[j]*v[i] for i,j in ((1,2),(2,0),(0,1))]
def determinant(rows):
    a,b,y=rows
    return sum(x*t for x,t in zip(cross(a,b),y))%q

def runall():
    traces={2:-18,4:-34,12:-23,16:-60}
    vf=fixed()
    ts=mat(source('T317.json'))
    b=mat(source('beta.json'))
    assert b==b.transpose()
    I=ts**0
    TR=(I-ts).inv().transpose()
    ops={r:operator(r) for r in traces}
    for r,A in ops.items():
        assert A*b==b*A.transpose() and A*ts==ts*A
        assert sum(int(A[i,i]) for i in range(228))%q==traces[r]%q
    ns={r:read(f'nu{r}.json') for r in [2,4]}
    fs={r:read(f'f{r}_results.json')['results'] for r in [12,16]}
    allrows={}
    for D,rec in source('tangents.json').items():
        t=mat([rec['tangent']])
        v=mat([center_log(D)])
        data={}
        for r,A in ops.items():
            if not allowed(r,D):continue
            assert (-int(D))*r<79**2
            Q=int((t*b*(t*A).transpose())[0,0])
            Hc=int((-2*t*b*TR*(v*A).transpose())[0,0])
            Hf=int((t*b*TR*vf[r].transpose())[0,0])
            H=(Hc+Hf)%q
            if r in (12,16):
                entry=fs[r][D]
                assert Q==fs[12][D]['Q'][0 if r==12 else 2]
                assert H==entry[f'H_{r}'] and Hc==entry[f'center_height_{r}'] and Hf==entry[f'fixed_height_{r}']
                nu=entry[f'nu_{r}']
            else:nu=ns[r][D]['nu']
            data[r]=dict(trace=traces[r],Q=Q,H_image=Hc,H_fixed=Hf,H=H,nu=nu,L=(nu-H)%q)

        tests={}
        for r in [2,4]:
            if r not in data:continue
            N=[r,12,16]
            R=[[data[j][x] for j in N] for x in ['trace','Q','L']]
            det=determinant(R)
            assert int(mat(R).det())==det and gcd(*R[0])==1
            veca=cross(R[0],R[1])
            z=gcd(*veca)
            assert z and z%q
            a=[i//z for i in veca]
            assert sum(x*t for x,t in zip(a,R[0]))==0 and dot(a,R[1])==0
            ell=dot(a,R[2])
            assert ell*z%q==det
            tests[r]=dict(n=N,rows=R,determinant=det,coefficients=a,L_Z=ell)
            note(D,N,det,'Z',a,ell)
        allrows[D]=dict(columns=data,tests=tests)
    put('rank79.json',dict(all_7_pass=all(any(t['determinant'] for t in x['tests'].values()) for x in allrows.values()) and len(allrows)==7,centers=allrows,scope='conditional on support and height inputs'))
    assert read('rank79.json')['all_7_pass']
if __name__=='__main__':runall()
