# Supplementary data for the odd-party constructions

Run `bash check.sh` here on Linux with GCC, G++ supporting C++20 and OpenMP, and Python 3. Keep assertions enabled. The checks use integer arithmetic and at most four OpenMP threads.

* The eleven-party formula and two independent tests are in ame11_12.
* The fifteen-party ternary generators in rows.txt have X coordinates followed by Z coordinates. The checks in verify.cpp use all complementary eight-sets and also enumerate the stabilizer.
* The files lit_nN_rQ.matrix contain the symplectic generators from the Grassl Code Tables cited in the paper. The header records the prime, party count, number of prime-dimensional systems per party and row count. The check in check_symplectic.c tests commutation and every balanced cut.
* In odd-ame, see README.md for the witness list. Binary8.txt gives rank eight at two levels. See five.md and triple.md for dimensions 15, 20 and 60 at fifteen parties. The pure state at 40 levels and the two seventeen-party states of rank nine are in translate.md. See harmonic.md and frames.md for the weighted constructions, spin.md for spin15.txt, bell10.md for Bell10.txt and spin30new.md for the rank-eight states at 30 and 42. See joint.md for Six17.txt and Pair17.txt. In isolation the eleven binary and fourteen ternary stabilizers of Six17.txt give ranks 64 and 27. The 28 binary stabilizers of Pair17.txt give rank 64 at four levels.
* For 12 at fifteen parties see six12.md. For 28 see translate28.md. For 35 and 140 see translate35.md and lift35.md. For 840 see bridge840.md. For 420 see pack420.md. For the 11-level parent see parent11.md.
* coverage.cpp checks the exact lists printed in the paper. All ranks are upper bounds. The calculation uses the parent families cited in the paper.
* For AME(19,16), AME(19,504), coverage from d = 13,530,091 and bounds for all odd party counts, see [odd-ame-n19](odd-ame-n19/README.md). Run `bash odd-ame-n19/check.sh` separately (C++20 and Python 3.9 or later).

## Index of the inputs in Appendix H

| Parties | Local factors | Rank | Certificate or source |
|---|---|---|---|
|15|2|8|Binary8.txt|
|15|3|9|rows.txt|
|15|4|4|Six12.txt, binary rows|
|15|5|5|AME(14,5) from Ball and one maximally mixed system|
|15|2 × 3|24|spin15.txt|
|15|2 × 5|10|Bell10.txt|
|15|4 × 3|6|Six12.txt|
|15|3 × 5|9|Fifteen.txt|
|15|4 × 5|2|Twenty.txt|
|15|4 × 7|1|Pure28.txt|
|15|2 × 3 × 5|8|Spin30.txt|
|15|5 × 7|1|Pure35.txt|
|15|8 × 5|1|Pure40.txt|
|15|2 × 3 × 7|8|Spin42.txt|
|15|4 × 3 × 5|9|Sixty.txt|
|15|4 × 5 × 7|1|Pure35.txt and Twenty.txt|
|15|4 × 5 × 7 × 3|1|Pack420.txt and Weights420.txt|
|15|8 × 5 × 3 × 7|1|Pure40.txt and Bridge840.txt|
|17|2|64|Six17.txt, binary rows|
|17|3|27|Six17.txt, ternary rows|
|17|4|64|Pair17.txt, binary rows|
|17|2 × 3|216|Six216.txt|
|17|4 × 3|128|Pair128.txt|
|17|8 × 3|9|Three24.txt|
|17|16 × 3|9|Three48.txt|
