from points79 import *
g=228
def mat(rows):return nmod_mat(rows,q)
def powers(v,T):
    A=mat([v]);L=[]
    for _ in range(g):L.append(list(map(int,A.entries())));A=A*T
    return mat(L)
def main():
    T=mat(read(root/'T7.json'));K=mat(read(root/'T317.json'));assert T*K==K*T
    P=T.charpoly();assert P.gcd(P.derivative())==1
    tang=read(root/'tangents.json');sums={};ranks={};dets={}
    for D,s,sg,H,F in cases:
        rows=[]
        for h,t in F:
            j=(-h[0])%q;z=read(root/'logs'/f'{D}_{j}.json')
            assert z['j']==j and z['t']==t and z['D']==D
            if str(D) in tang:
                if 'point' not in z:
                    z['point']=tang[str(D)]['point']
                    save(f'logs/{D}_{j}.json',z)
                assert z['point']==tang[str(D)]['point'] and z['tan']==tang[str(D)]['tangent']
            else:
                tang[str(D)]=dict(j=j,point=z['point'],tangent=z['tan'],local_row=next(r['row'] for r in json.loads((root.parent/'local79'/'final_points.json').read_bytes())['points'] if r['D']==D),indices=[12,14,16],special_depth=2 if D==-4 else 1)
            rows.append(z['log']);M=powers(z['tan'],T);N=powers(z['cartier'],T)
            assert M*K==N and sum(a*pow(z['lift'],i,q*q) for i,a in enumerate(H))%(q*q)==0
            r=M.rank();dets[str(D)]=int(M.det())
            if r==g:assert M.solve(N)==K
            print('D j tangent rank log rank det',D,j,r,powers(z['log'],T).rank(),dets[str(D)],flush=True)
        v=[sum(y)%q for y in zip(*rows)];V=powers(v,T);sums[str(D)]=v;ranks[str(D)]=V.rank();dets[str(D)+'_logdet']=int(V.det())
        print('divisor log',D,'rank',V.rank(),'det',V.det(),flush=True)
    assert all(r==g for r in ranks.values())
    save('sums.json',sums);save('tangents.json',tang)
    save('stage_log_ranks.json',dict(stage='ordinary_log_ranks',ranks=ranks,determinants=dets,separator=7))
    print('PASS four full-rank logarithm matrices',flush=True)
if __name__=='__main__':main()
