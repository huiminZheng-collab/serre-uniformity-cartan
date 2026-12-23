"""Replay the local separation and endpoint checks. No network, no updates to the input records."""
from pathlib import Path
from subprocess import run
import sys
if not __debug__:
    raise RuntimeError('Enable assertions.')
d=Path(__file__).resolve().parent
jobs=[
    ('descent/gauge.py','descent/short.txt',['--short']),
    ('descent/gauge.py','descent/result.txt',[]),
    ('coverage.py','coverage.out',[]),
    ('brandt_separation.py','brandt_separation.out',[]),
    ('p107/test.py','p107/check.out',[]),
    ('p107/mixed.py','p107/mixed.out',[]),
    ('../serre73_wave3/check_final.py','last_check.out',[]),
]
for script,log,args in jobs:
    print('Checking',script,*args,flush=True)
    r=run([sys.executable,'-B','-X','utf8',str((d/script).resolve()),*args],cwd=d,
          capture_output=True,text=True,encoding='utf-8',errors='strict')
    if r.returncode:
        print(r.stdout,r.stderr)
        r.check_returncode()
    got=r.stdout.splitlines()
    want=(d/log).read_text(encoding='utf-8-sig').splitlines()
    if got!=want:
        import difflib
        print('\n'.join(difflib.unified_diff(want,got,fromfile=log,tofile=script,n=1))[:1200])
        raise AssertionError('Output changed. Inspect the difference before accepting it.')
print('PASS 7 local replays. This tests the saved data and arithmetic, not every geometric assertion.')

