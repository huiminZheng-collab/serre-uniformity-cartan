#!/usr/bin/env bash
# Offline verifier. The 79 computations are independent of every level-73 test.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs evidence
export TMPDIR="$PWD/logs" OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 GIT_NO_LAZY_FETCH=1
test "$(git -C evidence/source rev-parse HEAD)" = e713c3ff48163c4f59357b260868720b4204297b
git -C evidence/source diff --quiet HEAD -- level73 papers/tex/61 papers/tex/71
python3 -B -c "import sys,numpy,sympy; assert __debug__; print(sys.version, numpy.__version__, sympy.__version__)"
g++ --version
rebuild73(){
    g++ -std=c++17 -O3 -march=native scripts/tables.cpp -o logs/tables -lgmpxx -lgmp
    logs/tables > evidence/tables.txt 2>logs/tables.log
    python3 -B scripts/locate.py > logs/locate.log
    tail -1 logs/locate.log
}
rebuild79(){
    git -C evidence/source diff --quiet HEAD -- level79/inputs/local79/table317.txt level79/sieve/psi5_317.txt level79/sieve/psi5_1423.txt
    python3 -B scripts/build79.py
    g++ -std=c++17 -O2 -march=native logs/tables79.cpp -o logs/good79 -lgmpxx -lgmp
    logs/good79 > evidence/good79.txt 2>logs/good79.log
    python3 -B scripts/cm79.py > logs/cm79.log
    python3 -B scripts/locate79.py > logs/locate79.log
    tail -1 logs/locate79.log
}
tate_products(){
    g++ -std=c++17 -O3 -march=native scripts/tate.cpp -o logs/tate
    python3 -B -c "import json; [print(*r) for r in json.load(open('evidence/source/level73/serre73_wave2/curve/chosen.json'))]" | logs/tate > logs/tate.log
    g++ -std=c++17 -O3 -march=native -shared -fPIC jets/matrix.cpp -o logs/elim.so
}
verify_residues(){
    python3 -B scripts/differentials.py > logs/differentials.log
    tail -1 logs/differentials.log
}
join_rows(){
    python3 -B scripts/marks.py > logs/marks.log
    python3 -B scripts/finish.py | tee logs/finish.log
}
case "$1" in
    79) rebuild79 ;;
    local) rebuild73 ;;
    final) join_rows ;;
    residues) tate_products; verify_residues ;;
    73)
        rebuild73 > logs/progress-local.log 2>&1 & loc=$!
        bash rank/replay.sh > logs/progress-rank.log 2>&1 & rankjob=$!
        bash height/run.sh > logs/progress-height.log 2>&1 & heightjob=$!
        tate_products
        wait "$heightjob"
        bash jets/rerun.sh > logs/progress-jets.log 2>&1 & jetjob=$!
        wait "$loc"; wait "$rankjob"
        # The 155-term check uses the fully written CPU-independent jet file.
        wait "$jetjob"
        verify_residues
        join_rows
        (cd jets && sha256sum *.py *.cpp rerun.sh local293.md maps.json traced.npz verified_logs.json chart.npz cusps.npy *.log > evidence.sha256)
        echo 'PASS complete 73 replay'
        ;;
    *) echo "Run bash replay.sh 73, 79, local, residues or final" >&2; exit 2 ;;
esac

