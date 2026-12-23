from axis79 import mm,sq
M=(30,44,61,53);t=4;I=(1,0,0,1)
H=tuple((2*x-t*y)%79 for x,y in zip(M,I))
assert H==(56,9,43,23) and sq(H)==(47,0,0,47)
print('PASS -32 H=2M-tI',H,sq(H),flush=True)
