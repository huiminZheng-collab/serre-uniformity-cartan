# Load only function definitions, before the 73-specific driver.
from pathlib import Path
import ast,json
assert __debug__
path=Path('height/cm.py')
code=path.read_text().split('\ndata={}',1)[0]
exec(compile(ast.parse(code),str(path),'exec'))
targets={-4:1728,-8:8000,-11:-32768,-16:287496,-19:-96**3,-67:-5280**3,-163:-640320**3}
for d,j in targets.items():
    H,enclosure=polynomial(-d)
    assert H==[-j,1] and pow(d,39,79)==78
    print(d,forms(-d),j,enclosure[0])
assert pow(5,39,79)==1
print('x²−5 vanishes at',[i for i in range(79) if i*i%79==5])
print('PASS')
