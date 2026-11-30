#!/usr/bin/env python3
"""Fetch Kitamura's AME(9,6) data (not redistributed by this repository).

Downloads lean/AME96/Data.lean from github.com/KitaKen1/ame-9-6-lean at commit
500ee827dffbeed9bb2ed502adcd6690943a7463, verifies its SHA256, parses G, B, H,
C, and stores the file as data/reference/kitamura/Data.lean (gitignored).

  python data/reference/fetch_kitamura.py            # download
  python data/reference/fetch_kitamura.py --from F   # install a local copy F (offline)
Exit status 0 on success, 2 when the file cannot be obtained or verified.
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'code'))
from mixed_phase._paths import KITAMURA_DIR, KITAMURA_LEAN  # noqa: E402
from mixed_phase.reference import KITAMURA, parse_lean  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--from', dest='source', type=Path, help='install from a local copy instead of downloading')
    ap.add_argument('--timeout', type=float, default=20)
    a = ap.parse_args()
    try:
        if a.source:
            raw = a.source.read_bytes()
        else:
            req = urllib.request.Request(KITAMURA['url'], headers={'User-Agent': 'mixed-phase-ame6-fetch'})
            with urllib.request.urlopen(req, timeout=a.timeout) as r:
                raw = r.read()
    except Exception as e:      # network down, file missing, ...
        print(f'NOT FETCHED: {e}', file=sys.stderr)
        return 2
    digest = hashlib.sha256(raw).hexdigest()
    if digest != KITAMURA['sha256']:
        print(f"SHA256 MISMATCH: got {digest}, expected {KITAMURA['sha256']}", file=sys.stderr)
        return 2
    mats = parse_lean(raw.decode())
    KITAMURA_DIR.mkdir(parents=True, exist_ok=True)
    KITAMURA_LEAN.write_bytes(raw)
    print(f"OK: Data.lean sha256 {digest} -> data/reference/kitamura/Data.lean")
    for k in 'GBHC':
        print(k, mats[k][0], '...')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
