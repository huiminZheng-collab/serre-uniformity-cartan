#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD"
ulimit -s 32768
python3 -B cm.py | tee cm.log
g++ -std=c++17 -O3 residue.cpp -o residue -lgmpxx -lgmp
./residue > A.log
python3 -B weights.py | tee weights.log
python3 -B ordinary.py
g++ -std=c++17 -O3 -march=native ordinary.cpp -o ordinary -lgmpxx -lgmp
./ordinary < ordinary.in > ordinary.log
g++ -std=c++17 -O3 -march=native jets.cpp -o jets
./jets < jets.in > jets.log
python3 -B axes.py | tee axes.log
python3 -B coordinates.py | tee coordinates.log
python3 -B ranks.py | tee ranks.log
g++ -std=c++17 -O3 tate.cpp -o tate
./tate < jets.in > tate.log
python3 -B tate.py | tee tate-check.log
