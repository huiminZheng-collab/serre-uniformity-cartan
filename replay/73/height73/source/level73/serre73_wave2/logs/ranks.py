"""Cyclic ranks of ordinary log classes and tangent reconstruction of Cartier."""
from points import *
g=193
def mat(rows):return nmod_mat(rows,q)
def powers(v,T):
    A=mat([v]); L=[]
    for _ in range(g):
        L.append(list(map(int,A.entries())))
        A=A*T
    return mat(L)
def main():
    T=mat(read(base/'T5.json'))
    K=mat(read(base/'T293.json'))
    assert T*K==K*T
    P=T.charpoly()
    assert P.gcd(P.derivative())==1
    print('degrees of T5 factors',[(a.degree(),int(m)) for a,m in P.factor()[1]])
    sums={};ranks={};full=[]
    for D,s,sg,H,F in cases:
        rows=[]
        for h,t in F:
            j=(-h[0])%q
            z=read(root/'logs'/f'{D}_{j}.json')
            assert z['j']==j and z['t']==t and z['D']==D
            rows.append(z['log'])
            M=powers(z['tan'],T);N=powers(z['cartier'],T)
            assert M*K==N and sum(a*pow(z['lift'],i,q*q) for i,a in enumerate(H))%(q*q)==0
            r=M.rank()
            if r==g:
                assert M.solve(N)==K
                full.append(j)
            print('D j rank(tangent) rank(log) det(tangent)',D,j,r,powers(z['log'],T).rank(),int(M.det()),flush=True)
        v=[sum(y)%q for y in zip(*rows)]
        V=powers(v,T)
        print('trace log',D,'rank',V.rank(),'det',V.det(),'entries',v[:8],flush=True)
        sums[str(D)]=v;ranks[str(D)]=V.rank()
    print('individual reconstruction',full)
    assert full
    (root/'sums.json').write_text(json.dumps(sums))
    assert max(ranks.values())==g
    print('PASS rank 193 achieved. Ranks of the three divisor orbits',ranks)
if __name__=='__main__':main()
