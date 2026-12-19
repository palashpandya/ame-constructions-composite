"""Check the placement, logical states and sufficient dimensions."""
import csv
import json
import sys
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod
from pathlib import Path


def placement(path, data):
    sites = list(range(19))
    maps = {7: sites, 8: data["permutation"], 9: data["nine"]}
    for perm in maps.values():
        assert all(type(i) is int for i in perm) and sorted(perm) == sites
    raw = {q: set() for q in maps}
    for line in path.read_text().splitlines():
        q, mask = map(int, line.split())
        raw[q].add(mask)
    assert len(raw[7] & raw[8]) == 95
    defects = {}
    for q, perm in maps.items():
        defects[q] = {sum(1 << perm[i] for i in sites if mask >> i & 1)
                      for mask in raw[q]}
    counts = [len(defects[q]) for q in maps]
    overlaps = [len(a & b) for a, b in combinations(defects.values(), 2)]
    assert counts == [1755, 1130, 735] and overlaps == [0, 0, 0]
    print("Defects at 7,8,9:", counts, "pairwise intersections:", overlaps)


def marginals(dims, branches):
    # Each branch is a list of (label tuple, squared numerator).
    total = prod(dims)
    support = [x for branch in branches for x, w in branch]
    assert len(support) == len(set(support))
    for axis, q in enumerate(dims):
        counts = [0] * q
        for branch in branches:
            traced = set()
            for x, w in branch:
                other = x[:axis] + x[axis+1:]
                assert other not in traced
                traced.add(other)
                assert type(w) is int and w > 0
                counts[x[axis]] += w
        assert counts == [total // q] * q


def logical_states(weights):
    assert len(weights) == 7 and all(len(row) == 8 for row in weights)
    terms = [((i, j, (i+j) % 9), w) for i, row in enumerate(weights)
             for j, w in enumerate(row)]
    marginals((7, 8, 9), [terms])
    for s in (7, 8):
        marginals((s, s+1), [[((i, i), s-i) for i in range(s)],
                             [((i, i+1), i+1) for i in range(s)]])
    print("AME(19,504):", len(terms), "terms, flat logical marginals; rank 2 at 56 and 72")


def coverage():
    with open("joint.csv") as src:
        rows = csv.DictReader(src)
        ranks = {int(row["r"]): int(row["joint"]) for row in rows}
    assert set(ranks) == {r for r in range(1, 5041) if 5040 % r == 0}
    ranks.update({56: 2, 72: 2, 504: 1})
    for r in sorted(ranks):
        for s in range(2, isqrt(r) + 1):
            if r % s == 0:
                ranks[r] = min(ranks[r], ranks[s] * ranks[r // s])

    # Enumerate only the possible failures of the maximal prime power split.
    gaps = []
    for r, rank in ranks.items():
        for q in range(1, rank):
            if gcd(r, q) == 1 and all(q % p or q % power == 0
                                      for p, power in [(2, 32), (3, 27), (5, 25), (7, 49)]):
                gaps.append(r * q)
    limit = max(r * rank for r, rank in ranks.items())
    assert ranks[210] == 64430 and limit == 13530300
    assert len(gaps) == len(set(gaps)) == 61552 and max(gaps) == 13530090
    print("19 tail", limit, "last gap", max(gaps), "count", len(gaps))
    print("AME(19,d) for every d >=", max(gaps) + 1)


def threshold(n, elementary=False):
    k = n // 2
    m = lcm(*range(1, 2*k+1)) if elementary else 2*lcm(*range(1, k+1))
    rest, powers = m, []
    for p in range(2, 2*k+1):
        if rest % p == 0:
            q = 1
            while rest % p == 0:
                rest //= p
                q *= p
            powers.append(q)
    assert prod(powers) == m
    return m + comb(n, k) * (prod(q+1 for q in powers) - m)


def bounds():
    for a in range(2, 256):
        middle = comb(a, a//2)
        old = lcm(*range(1, (a+1)//2 + 1))
        new = lcm(old, *range((a+1)//2 + 1, a+1))
        assert old * middle % new == 0 and middle <= 4**(a//2) and new <= 4**a
    for n in (*range(5, 102, 2), 127, 191, 255):
        assert threshold(n) <= (n//2) * 4**n and threshold(n, True) <= n * 8**n
    assert (threshold(19), threshold(19, True)) == (288224400, 1147679573040)
    print("General bounds at 19:", threshold(19), "(HZ),", threshold(19, True), "(RS only)")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled.")
    data = json.loads(Path("couplings.json").read_text())
    placement(Path(sys.argv[1]), data)
    logical_states(data["weights"])
    coverage()
    bounds()
    print("PASS")
