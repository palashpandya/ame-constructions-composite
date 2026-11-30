"""Repository locations.  Everything is resolved relative to this file; no
absolute paths are stored anywhere in the package, data or results."""
from __future__ import annotations

from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / 'data'
RESULTS = REPO / 'results'
REFERENCE = DATA / 'reference'
KITAMURA_DIR = REFERENCE / 'kitamura'          # populated only by fetch_kitamura.py
KITAMURA_LEAN = KITAMURA_DIR / 'Data.lean'      # never committed (see .gitignore)

STATE_FILES = {(9, 6): DATA / 'ame_9_6.jsonl', (7, 6): DATA / 'ame_7_6.jsonl'}
RUNS_FILE = DATA / 'construction_runs.json'
FAMILIES_FILE = DATA / 'families.json'
SUMS_FILE = DATA / 'SHA256SUMS.json'


def rel(path) -> str:
    """Repository-relative label for provenance records."""
    return Path(path).resolve().relative_to(REPO).as_posix()
