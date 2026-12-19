#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic verify.cpp -o "$work/verify"
"$work/verify" "$work"
cmp joint.csv "$work/joint.csv"
python3 -B check.py "$work/defects.txt"
