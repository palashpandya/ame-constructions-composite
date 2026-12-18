# Coupled logical states for odd numbers of parties

All checks below concern existence. None of the thresholds is a nonexistence claim below the indicated dimension.

| Parties | Local dimension | Rank | File | Balanced cuts |
|---|---|---|---|---|
| 15 | 6 | 24 | spin15.txt | 6435 |
| 15 | 10 | 10 | Bell10.txt | 6435 |
| 15 | 12 | 6 | Six12.txt | 6435 |
| 15 | 15 | 9 | Fifteen.txt | 6435 |
| 15 | 20 | 2 | Twenty.txt | 6435 |
| 15 | 28 | 1 | Pure28.txt | 6435 |
| 15 | 30 | 8 | Spin30.txt | 6435 |
| 15 | 35 | 1 | Pure35.txt | 6435 |
| 15 | 40 | 1 | Pure40.txt | 6435 |
| 15 | 42 | 8 | Spin42.txt | 6435 |
| 15 | 60 | 9 | Sixty.txt | 6435 |
| 15 | 140 | 1 | Pure35.txt + Twenty.txt | 6435 |
| 15 | 420 | 1 | Pack420.txt + Weights420.txt | 6435 |
| 15 | 840 | 1 | Pure40.txt + Bridge840.txt | 6435 |
| 17 | 6 | 216 | Six216.txt | 24310 |
| 17 | 12 | 128 | Pair128.txt | 24310 |
| 17 | 24 | 9 | Three24.txt | 24310 |
| 17 | 48 | 9 | Three48.txt | 24310 |

For the binary stabilizer of rank eight at two levels see Binary8.txt and binary8.cpp. For rank four at four levels use the first 28 binary rows of Six12.txt, see six12.md.

See frames.md for the weighted construction. Six17.txt and Pair17.txt give the seventeen-party code factors at two, three and four levels.

See translate28.md, translate35.md and lift35.md for the translates at fifteen parties. See five.md for 15 and 20 levels and triple.md for 60.

Spin30.txt gives the rank-eight witness in spin30new.md, which also covers Spin42.txt. The column elimination in audit2830.cpp independently tests the placements at 28 and 30. Concatenate Pure28.txt and Spin30.txt in that order on standard input.

Six12.txt gives the rank-six witness in six12.md. Six216.txt uses the product frame in harmonic.md.

See bridge840.md for the weighted branches at 840 levels, pack420.md for the four-code sum at 420 levels, bell10.md for the rank-ten state and parent11.md for the 11-level parent.
