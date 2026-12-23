import beta79 as data
q=data.q
assert len(data.pick)==228 and int(data.A.det())
extra=data.S['extra'];relations=data.coords(extra)*data.A.inv()
assert relations*data.A==data.coords(extra)
print('pivot determinant',data.A.det(),'extra rows',len(extra),flush=True)
forced=[]
for a,b in ((4,11),(4,67),(11,67)):
    hor={}
    for line in (data.here/f'h{a}_{b}.out').read_text().splitlines():
        n,x,y,z,h=map(int,line.split());assert (x-2*y+z)%q==h and n not in hor;hor[n]=h
    assert sorted(hor)==data.ns
    def rows(ns):
        return data.mat([[hor[n],int((data.v[a].transpose()*data.E*data.brandt(n)*data.v[b])[0,0])%q] for n in ns])
    err=data.tab(rows(extra)-relations*rows(data.pick))
    unknown=[(-x*pow(c,-1,q))%q for x,c in err]
    print(a,b,'forced coefficients',unknown,flush=True)
    assert unknown==[data.vertical_factor]*len(extra)
    forced+=unknown
assert forced and data.vertical_factor*78%q==data.q79
print('PASS',len(forced),'individual equations force',data.vertical_factor,flush=True)
