"""Projective coordinates recovered from raw jets for every geometric mark."""
from axes import *
from collections import defaultdict
root=Path('../source/level73')
e=root/'serre73_wave3'
b=root/'serre73_wave2'
def read(f):return json.loads(f.read_text())
Drows=[]
seen=set()
actual=defaultdict(set)
expected=defaultdict(set)
def norm(x):
    r=[(v,0) if type(v)==int else tuple(v) for v in x]
    d=inv(next(v for v in r if v!=o))
    return tuple(mul(t,d) for t in r)
def bar(row):return tuple((x,-y%q) for x,y in row)
def consume(D,row):
    t=norm(row)
    expected[D].add(t);expected[D].add(bar(t))
for path in ['jets_M.log','ordinary_M.log']:
    for line in Path(path).read_text().splitlines():
        D,a,b0,ix,*v=map(int,line.split())
        assert len(v)==456
        for flag in range(1+bool(b0)):
            row=norm(zip(v[::2],v[1::2]))
            if flag:row=bar(row)
            assert row not in seen
            seen.add(row);actual[D].add(row)
            Drows.append(dict(D=D,j=[a,-b0%q if flag else b0],index=ix,conjugate=flag,coords=row))
for d,x in read(b/'curve/tangents.json').items():consume(int(d),x['point'])
for d,rows in read(b/'logs/inners.json').items():
    for j,row in rows:consume(int(d),row)
for d in [8,20,44,80]:
    rows=read(e/f'packet25/coords{d}.json')
    for entry in ([rows] if type(rows)==dict else rows):
        for r in entry['rows']:consume(-d,r['P'])
for x in read(e/'packet13/coords13.json'):consume(x['D'],x['coord'])
for d in sorted(expected):print(d,len(actual[d]),len(expected[d]),len(actual[d]&expected[d]))
assert actual==expected and len(seen)==356
Path('M.json').write_text(json.dumps(Drows,separators=(',',':')))
print('PASS all projective rows by D')
