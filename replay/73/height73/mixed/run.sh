#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TMPDIR="$PWD"
build_dir="$(mktemp -d "$PWD/build.XXXXXXXX")"
trap 'rm -f "$build_dir/norms" "$build_dir/all73"; rmdir "$build_dir"' EXIT
g++ -std=c++17 -Wall -Wextra -O3 norms.cpp -o "$build_dir/norms"
g++ -std=c++17 -Wall -Wextra -O3 all73.cpp -o "$build_dir/all73"
"$build_dir/norms" 1 > unmarked.log
"$build_dir/norms" 2 > mixed.log
"$build_dir/all73" 43 31 > direct43_31.log &
p1=$!
"$build_dir/all73" 43 83 > direct43_83.log &
p2=$!
"$build_dir/all73" 31 83 > direct31_83.log
wait "$p1"
wait "$p2"
python3 -B witnesses.py > minimal.log
python3 -B verify.py | tee verify.log
python3 -B bounds.py > bounds.log
python3 -B resultant217.py > resultant217.log
sha256sum --check reference.log
