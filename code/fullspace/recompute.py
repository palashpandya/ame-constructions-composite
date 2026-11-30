"""Recompute full-state sector Grams with the existing exact modular engine.

Use --blocks 0,1 for a short check, or --blocks all for a complete state sweep.
A partial sweep must not be interpreted as a complete kernel bound.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np
import fs9
import fs9b

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('state')
parser.add_argument('--blocks',default='0,1')
parser.add_argument('--output',type=Path)
args=parser.parse_args()
st=fs9.State(args.state)
st.prep()
fs9._walsh_setup(st)
fs9b.prep_b(st)
blocks=st.reps if args.blocks=='all' else [int(x) for x in args.blocks.split(',')]
assert len(set(blocks))==len(blocks) and all(k in st.reps for k in blocks)
rows=[]
start=time.monotonic()
for k in blocks:
    upper={}
    ranks={}
    for p in [1000003,999979,999961]:
        fs9.PRIME=p
        fs9.R3=fs9.cube_root_mod(p)
        fs9.WV=np.array([1,fs9.R3,fs9.R3**2%p],dtype=np.int64)
        gram,_,_=fs9b.gram_s(st,k,modp=True)
        r=fs9.batched_rank_mod(gram,p)
        ranks[str(p)]=r.tolist()
        upper[str(p)]=int((st.bs-r).sum())
    rows.append({'k':k,'real_multiplier':1 if k==st.neg(k) else 2,
                 'nullity_upper':min(upper.values()),'by_prime':upper,'ranks':ranks})
result={'state':args.state,'N':st.N,'complete':blocks==st.reps,'sectors':len(rows),
        'seconds':round(time.monotonic()-start,3),'blocks':rows}
if result['complete']:
    result['kernel_real_upper']=sum(b['real_multiplier']*b['nullity_upper'] for b in rows)
if args.output:
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=1)+'\n')
print('PASS recomputed sector ranks:',args.state,'sectors',len(rows),'complete',result['complete'])
if result['complete']:print('Full real-kernel upper bound:',result['kernel_real_upper'])
else:print('PARTIAL sweep. No total kernel dimension is claimed.')
