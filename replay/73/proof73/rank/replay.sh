#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export TMPDIR="$PWD/logs"
export OPENBLAS_NUM_THREADS=1
test "$(git -C ../evidence/source rev-parse HEAD)" = e713c3ff48163c4f59357b260868720b4204297b
python3 -B manin.py | tee logs/manin.out
g++ -Wall -Wextra -O3 -std=c++17 operators.cpp -o logs/operators
logs/operators > logs/operators.out
python3 -B -u check.py | tee logs/check.out
python3 -B -u archived.py > logs/archived.out
python3 -B -u derivative.py | tee logs/derivative.out
python3 -B -u cm.py > logs/classes.out
python3 -B -c 'import json; G,S=json.load(open("../evidence/source/level73/serre73_wave2/logs/phi_rat.json"));print(*G,*S)' > logs/phi-rational.txt
g++ -Wall -Wextra -O3 -std=c++17 laurent.cpp -lgmpxx -lgmp -o logs/laurent
logs/laurent | tee logs/laurent.out
python3 -B -u phi.py > logs/phi.out
tail -n 1 logs/archived.out logs/classes.out logs/phi.out
sha256sum *.py *.cpp replay.sh logs/*.out logs/*.json sources/Dogra.pdf > logs/manifest.sha256
