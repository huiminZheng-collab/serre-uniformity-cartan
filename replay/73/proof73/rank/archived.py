"""Cross-check the PARI source matrices. The proof uses operators.cpp instead."""
from pathlib import Path
import json,hashlib
import numpy as np
import check
assert __debug__
own=check.op
def read(l,N=5329):
    if N==73:return own(l,N)
    f=check.source/f'matrix{l}.txt'
    data=f.read_bytes()
    print(l,hashlib.sha256(data).hexdigest())
    den,rows=data.decode().splitlines()
    assert den=='1'
    A=np.array(json.loads(rows.replace('~','')),dtype='int64').T
    assert A.shape==(450,450) and abs(A).max()<100000
    return A
if __name__=='__main__':
    check.op=read
    check.prove()
