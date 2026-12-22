from axis79 import *
from flint import nmod_poly
def factor_for(D):
    H=read(root/'support_packets.json')[str(D)]['class_polynomial']
    fac=nmod_poly(H,q).factor()[1]
    return [(list(map(int,f.coeffs())),m) for f,m in fac]
