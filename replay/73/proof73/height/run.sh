#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD"
export OPENBLAS_NUM_THREADS=1
source_dir=../evidence/source
test "$(git -C "$source_dir" rev-parse HEAD)" = e713c3ff48163c4f59357b260868720b4204297b
python3 -B -c 'import numpy,sys; print(sys.version, numpy.__version__)'
g++ --version
python3 -B cm.py > cm.log
python3 -B modular.py > modular.log
g++ -std=c++17 -O3 -Wall -Wextra -ftrapv horizontal.cpp -o horizontal
./horizontal > horizontal.tsv
python3 -B vertical.py > vertical.log
python3 -B beta.py > beta.log
tail -n 1 cm.log modular.log vertical.log beta.log
sha256sum -c evidence.sha256
