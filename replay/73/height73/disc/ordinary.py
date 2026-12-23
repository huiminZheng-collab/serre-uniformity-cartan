from weights import *
with open('ordinary.in','w') as stream:
    emit(stream,[read(b/'curve/chosen.json'),read(b/'curve/basis.json')['C'],read(b/'curve/T293.json')])
    for file in sorted((d/'logs').glob('*.json')):
        r=read(file)
        W=shift(r['lift'],0,0)
        emit(stream,[r['D'],r['j'],r['t'],[x//q for x,y in W],r['tan'],r['log'],r['cartier']])
