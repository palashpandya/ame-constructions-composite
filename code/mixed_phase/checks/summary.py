"""Collect results/<check>.json into results/summary.json and print a table."""
from __future__ import annotations

import argparse
import json

from .._paths import RESULTS, rel
from .common import FAIL, environment

ORDER = ('integrity', 'certificates', 'reproduce', 'dense_ame', 'lu_invariants', 'tangent_screen',
         'families', 'dense_families', 'free_edges')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--full', action='store_true')
    ap.add_argument('--wall', type=float, default=None)
    a = ap.parse_args()
    suffix = '_full' if a.full else ''
    rows = []
    for name in ORDER:
        p = RESULTS / f'{name}{suffix}.json'
        if not p.exists():
            rows.append(dict(check=name, status='MISSING'))
            continue
        r = json.loads(p.read_text())
        rows.append(dict(check=name, status=r['status'], seconds=r['seconds'], peak_rss_mib=r['peak_rss_mib'],
                         parts={k: v['status'] for k, v in r['parts'].items()}))
    out = dict(mode='full' if a.full else 'fast', wall_seconds=a.wall, environment=environment(), checks=rows)
    path = RESULTS / f'summary{suffix}.json'
    path.write_text(json.dumps(out, indent=1) + '\n')
    print(f"{'check':16s} {'status':8s} {'seconds':>8s}  parts (PASS / NOT RUN / FAIL)")
    for r in rows:
        ps = list(r.get('parts', {}).values())
        print(f"{r['check']:16s} {r['status']:8s} {r.get('seconds', 0):8.1f}  "
              f"{ps.count('PASS')} / {ps.count('NOT RUN')} / {ps.count('FAIL')}")
        for k, v in r.get('parts', {}).items():
            if v != 'PASS':
                print(f'{"":27s}{v}: {k}')
    if a.wall is not None:
        print(f'total wall time {a.wall:.0f} s -> {rel(path)}')
    bad = any(r['status'] in (FAIL, 'MISSING') for r in rows)
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())
