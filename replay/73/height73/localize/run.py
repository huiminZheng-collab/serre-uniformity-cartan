"""Rebuild in a temporary subdirectory here. Run with python3 -B run.py."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os, sys
root=Path(__file__).resolve().parent
os.chdir(root)
with TemporaryDirectory(dir=root) as tmp:
    run(['g++','-std=c++17','-O3','-ftrapv','good.cpp','-lgmpxx','-lgmp','-o',tmp+'/good'],env={**os.environ,'TMPDIR':tmp},check=True)
    with open('good.log','wb') as a,open('field.log','wb') as b:
        run([tmp+'/good'],stdout=a,stderr=b,check=True)
for script,log in [('elliptic.py','elliptic.log'),('cm.py','cm.log'),('local.py','check.log')]:
    with open(log,'wb') as f:run([sys.executable,'-B',script],stdout=f,check=True)
print(Path('field.log').read_text(),Path('check.log').read_text())
