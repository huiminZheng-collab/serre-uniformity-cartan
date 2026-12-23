#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export OPENBLAS_NUM_THREADS=1 TMPDIR="$PWD"
g++ -O3 -march=native -fPIC -shared matrix.cpp -o matrix.so
cp matrix.so solver.so
g++ -O3 -fPIC -shared poly.cpp -lgmp -o poly.so
python3 -B maps.py > maps.log
python3 -B check_basis.py > basis.log
python3 -B check_phi.py > phi.log
python3 -B -c 'import chart; chart.construct(); chart.charts()' > chart.log
python3 -B quadrics.py > quadrics.log
python3 -B jets.py > jets2.log
python3 -B bridge.py > bridge.log
if test -r ../logs/cusp36.bin; then python3 -B compare.py > compare.log; fi
if test -r ../logs/cusp36.bin; then python3 -B all_hecke.py > all_hecke.log; fi
