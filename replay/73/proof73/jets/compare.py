from check_basis import *
F=np.load('cusps.npy')
for i,r in enumerate(F,1):
    actual=np.fromfile(Path('../logs')/f'cusp{i}.bin',dtype='<u2').reshape(228,-1).T
    assert np.array_equal(actual[:len(r)],r)
print('PASS comparison against direct two-prime CRT convolution',F.size)
