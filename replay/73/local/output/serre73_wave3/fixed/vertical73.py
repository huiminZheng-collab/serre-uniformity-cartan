"""Treat the vertical coefficient as an unknown. Inherit the original Brandt operators and horizontal sums."""
from pathlib import Path
import sys
if not __debug__:raise RuntimeError("assertions required")
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'serre73_wave2'/'height'))
import beta as data
q=data.q
assert len(data.pick)==193 and int(data.A.det())==48
extra=sorted(set(data.ns)-set(data.pick))
assert len(extra)==18
relations=data.coords(extra)*data.A.inv()
assert relations*data.A==data.coords(extra)
print("pivot determinant",data.A.det(),"extra rows",extra)
for a,b in ((43,31),(43,83),(31,83)):
    hor={}
    for line in (data.here/f'h{a}_{b}.out').read_text().splitlines():
        n,x,y,z,h=map(int,line.split())
        assert (x-2*y+z)%q==h and n not in hor
        hor[n]=h
    assert sorted(hor)==data.ns
    def rows(ns):
        return data.mat([[hor[n],int((data.v[a].transpose()*data.brandt(n)*data.v[b])[0,0])%q] for n in ns])
    err=data.tab(rows(extra)-relations*rows(data.pick))
    unknown=[(-x*pow(c,-1,q))%q for x,c in err]
    print(a,b,'slopes',[c for x,c in err],'forced coefficients',unknown)
    assert unknown==[124]*18
    assert all((x+c*t)%q for x,c in err for t in [0,-124,248])
assert 124*72%q==data.q73==138
print('PASS 54 individual equations force 124. Conditional on Brandt data, horizontal sums and Hecke relations.')
