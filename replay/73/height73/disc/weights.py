"""Read A.log from residue.cpp. Reconstruct Phi, check source only afterwards. Write test inputs for jets.cpp."""
from pathlib import Path
from collections import Counter
from json import loads
from hashlib import sha256
if not __debug__:raise RuntimeError('assertions required')
p=Path('../source/level73')
b=p/'serre73_wave2'
d=b/'logs'
e=p/'serre73_wave3'
q=293
m=q*q
def read(x):return loads(x.read_text())
A=[int(i) for i in Path('A.log').read_text().split()]
assert len(A)==m+q+1
R=[[0]*(q+2) for _ in range(q+2)]
for i in range(1,q):
    for j in range(q+1):
        R[i][j]=A[i+q*j]
        R[j][i]=A[i+q*j]
R[0][0]=A[0];R[q][q]=A[-1]
R[0][q]=R[q][0]=(A[q]-R[1][0])%q
check=[0]*len(A)
for i in range(q+1):
    for j in range(q+1):check[i+q*j]=(check[i+q*j]+R[i][j])%q
assert check==A
P=[[x*q for x in r] for r in R]
P[q+1][0]=P[0][q+1]=1
for i in [1,q]:P[i][i]=(P[i][i]-1)%m
assert P==read(d/'phi.json')
print('Phi congruent, entries',len(P)**2,'A SHA256',sha256(Path('A.log').read_bytes()).hexdigest())
def shift(u,v,w):
    # Evaluate at source u+v*sqrt2, shift target Y by u+w*sqrt2
    result=[]
    for row in reversed(P):
        x=y=0
        for r in reversed(row):
            x,y=(u*x+2*v*y+r)%m,(v*x+u*y)%m
        z=[]
        for a,b1 in result:
            z.append(((x+u*a+2*w*b1)%m,(y+w*a+u*b1)%m))
            x,y=a,b1
        z.append((x,y))
        result=z
    assert result[-1]==(1,0)
    return result[-2::-1]
def pair(x):
    if type(x)==int:return [x,0]
    return x
def emit(stream,x):
    if isinstance(x,(list,tuple)):
        for h in x:emit(stream,h)
    else:print(x,end=' ',file=stream)
def test():
    packets=read(b/'divisors/packets.json')
    J=read(b/'curve/chosen.json')
    base=read(b/'curve/basis.json')['C']
    Hecke=read(b/'curve/T293.json')
    cnt=Counter()
    wout=open('jets.in','w')
    emit(wout,[J,base,Hecke])
    for file in sorted([*(d/'logs').glob('*.json'),*d.glob('ss*.json'),*(e/'packet13').glob('log*.json'),*(e/'packet25').glob('log*.json'),*(e/'packet25').glob('jet*.json')]):
        r=read(file)
        D=r.get('D') or -int(file.stem[2:])
        u,v=pair(r['lift'])
        j=pair(r['j'])
        assert j==[u%q,v%q]
        packet,=[x for x in packets[str(D)] if x['j'][0]==j[0]]
        assert packet['lift'][0]==u and packet['lift'][1] in {v,-v%m}
        assert j not in ([0,0],[1728%q,0])
        W=shift(u,-v,v)
        assert all(not (a%q or b1%q) for a,b1 in W)
        val=[[a//q,b1//q] for a,b1 in W]
        ordinary=abs(packet['trace_square'])!=586
        if ordinary:
            assert not v and val[-1]==val[-2]==[0,0]
            t=sum(1 if z==q-1 else -z for z in [pow(x**3-(3*x+2)*u*pow(u-1728,-1,q),146,q) for x in range(q)])
            assert t==packet['trace'] and t
            assert val==[[x,0] for x in r['wt']]+[[0,0]]
            count=1
        else:
            assert val[-1]!=[0,0] and val==[pair(x) for x in r['weights']]
            rows=r.get('rows') or r.get('records') or [r]
            count=len(rows)
            emit(wout,[D,j,int(packet['trace_square']<0),count,val])
            for x in rows:
                emit(wout,[[pair(y) for y in (x.get('tan') or x.get('tangent'))],[pair(y) for y in x['log']]])
        if v:
            wrong=shift(u,v,v)
            assert any(a%q or b1%q for a,b1 in wrong)
            other=shift(u,v,-v)
            assert other==[(a,-b1%m) for a,b1 in W]
            cnt['bad_source_detected']+=1
        extra=shift(u+q,-v,v)
        assert all(extra[i]==W[i] for i in range(len(W)) if i not in (0,q-1))
        assert all((extra[k][0]-W[k][0])%m==(q if k==0 else -q%m) for k in [0,q-1])
        cnt['ordinary' if ordinary else 'SS']+=1
        cnt['geometric']+=count*(1+bool(v))
        print('D',D,'j',j,'u',[u,v],'ord' if ordinary else 'SS','reps',count,'last',val[-1])
    print(cnt)
    assert cnt==Counter(ordinary=7,SS=13,geometric=356,bad_source_detected=5)
    wout.close()
if __name__=='__main__':test()
