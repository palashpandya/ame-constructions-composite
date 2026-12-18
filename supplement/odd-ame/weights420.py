from itertools import combinations
from pathlib import Path
rows=[tuple(map(int,line.split())) for line in Path('Weights420.txt').read_text().splitlines()]
assert len(rows)==28
assert sum(r[-1] for r in rows)==1260
for i,k in enumerate([4,5,7,9]):
    assert all(len(r)==5 and 0<=r[i]<k and r[4]>0 for r in rows)
    assert all(sum(r[4] for r in rows if r[i]==j)==1260//k for j in range(k))
for (b,q,s,t,_),(B,Q,S,T,_) in combinations(rows,2):
    assert (b,s)!=(B,S) and (q,s)!=(Q,S)
    if (b,q)==(B,Q):
        assert t!=T and t//3==T//3
print("Pack420 all four uniform marginals and 378 cross-term checks passed")
