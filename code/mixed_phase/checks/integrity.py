"""Data integrity: SHA256SUMS, record schema, attempt denominators."""
from __future__ import annotations

import json

from .._paths import DATA, RUNS_FILE, SUMS_FILE, STATE_FILES, rel
from ..records import load_families, load_records
from ..reference import kitamura_available
from .common import FAIL, NOT_RUN, PASS, Result, data_files, parse_args, sha256

REQUIRED = ('id', 'N', 'd', 'seed', 'index', 'S', 'G', 'B', 'H', 'C', 'certificate', 'construction', 'source')
CLAIMED = {  # (N, seed set) -> (attempts, certified), as stated in the source reports
    'N9 seed 507': ((9,), (507,), 20, 19),
    'N7 seed 507': ((7,), (507,), 100, 100),
    'N9 seeds 1101-1108': ((9,), tuple(range(1101, 1109)), 200, 194),
}


def main():
    args = parse_args(__doc__)
    res = Result('integrity', args)
    sums = json.loads(SUMS_FILE.read_text())
    actual = {p.relative_to(DATA).as_posix(): sha256(p) for p in data_files()}
    bad = sorted(k for k in set(sums) | set(actual) if sums.get(k) != actual.get(k))
    res.part('sha256sums', FAIL if bad else PASS, files=len(actual), mismatched=bad,
             summary=f'{len(actual)} data files match {rel(SUMS_FILE)}' if not bad else f'mismatch: {bad}')

    runs = json.loads(RUNS_FILE.read_text())['runs']
    problems = []
    ids = set()
    for (N, d), path in STATE_FILES.items():
        recs = load_records(N, d)
        for r in recs:
            missing = [k for k in REQUIRED if k not in r]
            if missing or any(len(r[k]) != N or any(len(row) != N for row in r[k]) for k in 'GBHC'):
                problems.append((r.get('id'), missing))
            if r['id'] in ids:
                problems.append((r['id'], 'duplicate id'))
            ids.add(r['id'])
            if r['source'].startswith('/'):
                problems.append((r['id'], 'absolute source path'))
        per_run = {}
        for r in recs:
            per_run[r['seed']] = per_run.get(r['seed'], 0) + 1
        for run in runs:
            if run['N'] == N and per_run.get(run['seed'], 0) != run['certified']:
                problems.append((run['source'], 'certified count differs from records'))
    res.part('schema', FAIL if problems else PASS, records=len(ids), problems=problems,
             summary=f'{len(ids)} records, unique ids, required fields present')

    for label, (Ns, seeds, attempts, certified) in CLAIMED.items():
        sel = [r for r in runs if r['N'] in Ns and r['seed'] in seeds]
        a = sum(r['attempts'] for r in sel)
        c = sum(r['certified'] for r in sel)
        res.part(f'denominator {label}', PASS if (a, c) == (attempts, certified) else FAIL,
                 attempts=a, certified=c, summary=f'{c}/{a} certified (claimed {certified}/{attempts})')

    fam = load_families()
    known = {r['id'] for N in (9,) for r in load_records(N)}
    res.part('families file', PASS if len(fam) == 3 and all(f['base'] in known for f in fam) else FAIL,
             families=fam, summary='3 Ising-edge families with valid base records')
    res.part('kitamura reference present', PASS if kitamura_available() else NOT_RUN,
             summary='Data.lean present with pinned SHA256' if kitamura_available()
             else 'absent: run data/reference/fetch_kitamura.py (checks that need it report NOT RUN)')
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
