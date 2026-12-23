from outer16 import *
rr.t_global=tt
mt,w=rr.cm_weights([-287496,1],294,full=True)
assert mt==287496%(q*q) and w[-1]==0
core.note('weights',w[:5],w[-1])
ct=rr.direct_context(base,-16,294,w)
assert ct['lookup']==lookup
ref=core.source('logs/-16_294.json')
assert ref['lift']==mt and ref['j']==int(j)==294 and ref['t']==tt
assert rr.verify_convolutions(ct,-16,w,samples=8)>=32
T=np.asarray(core.source('T317.json'),dtype=np.int64)
B=np.asarray(basis,dtype=np.int64)
def arr(M):
    return np.array([list(map(int,s)) for s in M.tolist()],dtype=np.float64)
FF=lin(K,lambda x:corr*x.frobenius())
coeff=2/delta
tr=[int((K.gen()**i*coeff).trace()) for i in range(80)]
C=nmod_mat([tr[i:i+40] for i in range(40)],q)
assert FF*C*FF.transpose()==C
entries=[]
for orb in orbs+[[H]]:
    case=[[] for i in range(r)]
    for J in orb:
        for k,row in enumerate(rr.ordinary_cases(ctx,J)):
            case[k].extend(row)
    entries.append(case)
def calculate(name,L):
    assert L.shape[0]==78 and L.shape[2]==40
    H=L.reshape(-1,40)
    EE=ct['EE'][:,:L.shape[1],:]
    right=EE.reshape(len(reps),-1).T
    Cf=C
    tables=[]
    for t in range(r):
        left=(H@arr(Cf)).reshape(len(reps),-1)
        v=left@right
        assert np.max(v)<2**53 and np.all(v==np.rint(v))
        tables.append(v.astype(np.int64)%q)
        Cf=Cf*FF.transpose()
    def orbit_trace(case):
        blocks={b:np.zeros(p,dtype=np.int64) for b,_ in chosen}
        for t,rows in enumerate(case):
            for b,i,nm,idx,sign in rows:
                blocks[b][nm]+=sign*tables[t][i,idx]
        return np.array([sum((pow(ep,k*i%p,q)+pow(ep,-k*i%p,q))*x for i,x in enumerate(blocks[b]))%q for b,k in chosen])
    out=np.array([orbit_trace(case) for case in entries])@B%q
    core.note(name,out[:,:6].tolist())
    key={'tan':'tan','log':'log','cartier':'cartier'}[name]
    assert list(out[-1])==ref[key]
    return out[:-1]
H=json.loads((here/'O16_points.json').read_bytes())
tans=calculate('tan',ct['tan0'])
assert np.array_equal(tans,[r['tan'] for r in H['records']])
cars=calculate('cartier',ct['cars'])
assert np.array_equal(cars,tans@T%q)
logs=calculate('log',ct['logs'])
for record,log,car in zip(H['records'],logs,cars):
    record.update(log=log.tolist(),cartier=car.tolist(),cartier_pass=True,scale_pass=True)
H.update(complete=True,closed_points=2,geometric_degree=40,cartier_all=True,scale_all=True,v=(logs.sum(axis=0)%q).tolist())
out=here/'O16_certificate.json'
if out.exists():assert json.loads(out.read_bytes())==H
else:out.write_text(json.dumps(H))
core.note('PASS O-16 v',H['v'][:12])
