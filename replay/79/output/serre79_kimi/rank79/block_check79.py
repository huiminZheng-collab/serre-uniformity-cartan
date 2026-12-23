from krylov import *
data=json.loads((here/'block79.json').read_bytes())
v=mod(Z([[x] for x in data['v']]),317)
K=mod(Z(data['K']),317)
U=mod(obtain(7),317)
coeff=json.loads((here/'P7_mod317.json').read_bytes())
assert len(coeff)==g+1 and coeff[-1]==1
w=v
for i in reversed(range(g)):
    w=U*w+int(coeff[i])*v
assert w==v*0
assert K*Z([[-int(coeff[i])] for i in range(g)])==U**g*v
assert K.rank()==g
print('P7(T7)v=0 and Krylov relation verified modulo 317')
print('PASS')
