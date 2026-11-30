"""Check the additional seven-party states with the existing exact AME criterion."""
from pathlib import Path
import argparse
import json
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'code'))
from mixed_phase.certificate import certify

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--all',action='store_true',help='check all 400 additional states')
args=parser.parse_args()
rows=[json.loads(line) for line in (root/'data/ame_7_6_remaining.jsonl').read_text().splitlines()]
old=[json.loads(line) for line in (root/'data/ame_7_6.jsonl').read_text().splitlines()]
assert len(rows)==400 and len(old)==100
assert len({r['id'] for r in rows+old})==500
runs=json.loads((root/'data/construction_runs_remaining.json').read_text())['runs']
assert sum(r['attempts'] for r in runs)==sum(r['certified'] for r in runs)==400
for run in runs:
    assert sum(r['seed']==run['seed'] for r in rows)==run['certified']
chosen=rows if args.all else [rows[i] for i in [0,99,199,299,399]]
for record in chosen:
    assert certify(record)['AME_certified'],record['id']
print(f'PASS additional N7 states: {len(chosen)}/{len(rows)} exact certificates, 500 total record IDs, 400/400 additional attempts')
