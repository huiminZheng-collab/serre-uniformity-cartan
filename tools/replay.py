"""Replay one public archive in a temporary directory. Do not disable Python assertions."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
RUNS = {
    'v2': ('cartan-41-43-v2-source', '.', ['anc/ancillary-replay.py']),
    'v3': ('cartan-41-43-47-53-v3-source', '.', ['verify.py']),
    '67-separation': ('cartan-separation-67-replay', 'level67_separation_20261215', ['verify.py', '--hash']),
    **{str(n): (f'cartan-level-{n}-replay', f'level{n}_closure_20261215',
                ['verify.py', '--hashes' if n == 71 else '--hash']) for n in (59, 61, 67, 71)}
}

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('Enable Python assertions and unset PYTHONOPTIMIZE.')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('key', choices=RUNS)
    args = cli.parse_args()
    filename, folder, cmd = RUNS[args.key]
    with tempfile.TemporaryDirectory(prefix='cartan-') as tmp:
        dest = Path(tmp).resolve()
        with ZipFile(ROOT / 'replay' / (filename + '.zip')) as bundle:
            for m in bundle.infolist():
                if not (dest / m.filename).resolve().is_relative_to(dest):
                    raise SystemExit('Unexpected member path')
            bundle.extractall(dest)
        subprocess.run([sys.executable, '-B', '-X', 'utf8', *cmd], cwd=dest / folder, check=True)
    print('Replay finished:', args.key)

if __name__ == '__main__':
    main()
