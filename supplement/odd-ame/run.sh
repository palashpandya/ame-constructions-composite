#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
for prog in bell10 binary8 pack420 spin42 bridge840 translate28 spin30new audit2830 harmonic parent11 translate35 frames cross pure three five sixty fullcheck spincheck;do
 g++ -std=c++20 -O3 "$prog.cpp" -o "$work/$prog"
done
"$work/cross" 15 3 <Pure40.txt
"$work/cross" 17 3 <Three24.txt
"$work/cross" 17 4 <Three48.txt
"$work/pure" 3 <Pure40.txt
"$work/three" 3 <Three24.txt
"$work/three" 4 <Three48.txt
"$work/sixty" <Sixty.txt
"$work/five" 1 <Fifteen.txt
"$work/five" 2 <Twenty.txt
"$work/fullcheck" 1 <Six17.txt
"$work/fullcheck" 2 <Pair17.txt
"$work/binary8" <Binary8.txt
"$work/spincheck" <spin15.txt
"$work/frames" <Pair128.txt
"$work/translate35" <Pure35.txt
python3 link35.py
"$work/parent11"
"$work/harmonic" <Six216.txt
"$work/translate28" <Pure28.txt
"$work/spin30new" <Spin30.txt
cat Pure28.txt Spin30.txt | "$work/audit2830"
"$work/spin42" <Spin42.txt
python3 weights840.py
"$work/bridge840" <Bridge840.txt
python3 weights420.py
"$work/pack420" <Pack420.txt
"$work/fullcheck" 2 <Six12.txt
"$work/bell10" <Bell10.txt
