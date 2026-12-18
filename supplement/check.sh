#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
gcc -O3 check_symplectic.c -o "$work/pure"
for f in lit*.matrix;do "$work/pure" "$f"|grep 'AME=yes';done
g++ -std=c++20 -O3 verify.cpp -o "$work/ternary"
"$work/ternary"
(cd ame11_12 && OMP_NUM_THREADS=4 bash test.sh)
bash odd-ame/run.sh
g++ -std=c++20 -O3 coverage.cpp -o "$work/coverage"
"$work/coverage"
