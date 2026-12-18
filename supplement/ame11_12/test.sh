#!/bin/bash
set -euo pipefail
tmp=$(mktemp -d)
g++ -std=c++20 -O3 -fopenmp verify.cpp -o "$tmp/verify"
g++ -std=c++20 -O3 replay.cpp -o "$tmp/replay"
"$tmp/verify"
if "$tmp/verify" 1 > "$tmp/control"; then exit 2; else test $? -eq 1; fi
grep 'common 18$' "$tmp/control"
python3 -B samples.py | "$tmp/replay"
