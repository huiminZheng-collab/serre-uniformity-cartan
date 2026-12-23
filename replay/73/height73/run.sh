#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 -B - <<'PY'
import get,hashlib
for name,(l,sha) in get.want.items():
    a=(get.p('source')/name).read_bytes()
    assert len(a)==l and hashlib.sha1(('blob %d\0'%l).encode()+a).hexdigest()==sha
print('Verified',len(get.want),'source blobs at',get.rev)
PY
(cd disc; python3 -B controls.py > controls.log)
(cd bad; g++ -O3 -std=c++17 -march=native -shared -fPIC linear.cpp -o linear.so)
if [[ "${1:-}" = '--quick' ]]; then
    sha256sum --check logs/outputs.sha256
    (cd mixed; sha256sum --check reference.log)
    (cd bad; python3 -B check.py; python3 -B end.py)
    exit 0
fi
echo 'Starting independent regenerations'
(
 cd bad
 export TMPDIR="$PWD"
 g++ -O3 -std=c++17 cusps.cpp -lgmpxx -lgmp -o cusps
 python3 -B -c "import json;[print(*i) for i in json.load(open('../source/level73/serre73_wave2/curve/chosen.json'))]" > choices.log
 ./cusps < choices.log > cusps.bin 2> cusps.log
 python3 -B forms.py > forms.log
) & cusp_job=$!
(
 cd bad
 export TMPDIR="$PWD"
 g++ -O3 -std=c++17 norm.cpp -lgmpxx -lgmp -o norm
 ./norm > norm.tsv 2> norm.log
 python3 -B graph.py > graph.log
) & norm_job=$!
(
 python3 -B localize/run.py > logs/localize.log
 bash disc/replay.sh > logs/disc.log
) & disc_job=$!
(
 cd bad
 python3 -B analytic.py > analytic.log
 python3 -B manin.py > manin.log
) & rank_job=$!
wait "$rank_job"
echo 'Rank computations complete'
bash mixed/run.sh > logs/mixed.log
wait "$disc_job"
echo 'Localization, jets, mixed heights complete'
wait "$norm_job"
wait "$cusp_job"
(cd bad; python3 -B check.py > check.log; python3 -B end.py | tee end.log)
sha256sum --check logs/outputs.sha256
echo 'Full offline replay passed'
