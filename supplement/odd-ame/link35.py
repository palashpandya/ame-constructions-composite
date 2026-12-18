from pathlib import Path
def rows(s):
 return [list(map(int,l.split())) for l in Path(s+'.txt').read_text().splitlines() if l.strip()]
q=rows('Pure35')[:16]
assert len(q)==16 and all(len(r)==30 for r in q)
p=list(map(int,Path('perm35.txt').read_text().split()))
assert sorted(p)==list(range(15))
assert [[r[i+h] for h in (0,15) for i in p] for r in rows('Twenty')[-16:]]==q
print('Pure35 shares quinary rows with permuted Twenty')
