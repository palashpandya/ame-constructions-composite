"""Validate saved full-space rank records, not newly computed matrix ranks."""
from pathlib import Path
import gzip
import hashlib
import json
import subprocess
import tempfile

root = Path(__file__).resolve().parents[2]
data = root/'data/fullspace'
index = json.loads((data/'index.json').read_text())['states']
states={r['id']:r for r in map(json.loads,(root/'data/ame_9_6.jsonl').read_text().splitlines())}
assert len(index)==214 and len({r['id'] for r in index})==214
with tempfile.TemporaryDirectory() as tmp:
    binary = Path(tmp)/'check_ranks'
    subprocess.run(['g++','-std=c++17','-O2',str(Path(__file__).with_name('check_ranks.cpp')),
                    '-o',str(binary)],check=True)
    complete = 0
    histogram = {}
    for record in index:
        if record['id']!='kitamura':
            state=states[record['id']]
            raw={k:state[k] for k in ['N','G','B','H','C']}
            assert hashlib.sha256(json.dumps(raw,sort_keys=True,separators=(',',':')).encode()).hexdigest()==record['matrix_sha256']
        path = data/'transcripts'/f"{record['id']}.json.gz"
        transcript = json.load(gzip.open(path,'rt')) if path.exists() else None
        has = transcript is not None
        assert has == (record['evidence']=='complete_rank_transcript')
        bs,ns = (transcript['sub_block_size'],transcript['n_sub']) if has else (1,1024)
        corrections = record['recheck']['blocks']
        header=[record['id'],9,bs,ns,record['n_blocks'],record['real_dim_covered'],
                record['kernel_real_dim'],record['kernel_real_dim_modp_upper'],
                record['lu_real_dim_by_blocks'],record['recheck']['kernel_real_dim_upper_best'],int(has),len(corrections)]
        lines=[' '.join(map(str,header))]
        for b in corrections:
            assert b['best_upper']==min(b['nullity_upper'].values())
            lines.append(f"{b['k']} {1 if b['self_conj'] else 2} {b['nullity_upper']['1000003']} {b['best_upper']}")
        if has:
            for k,w,sc,m,nf,nu,ranks,nfs in transcript['blocks']:
                assert len(ranks)==len(nfs)==ns
                lines.append(' '.join(map(str,[k,int(sc),m,nf,nu,*ranks,*nfs])))
        subprocess.run([str(binary)],input='\n'.join(lines)+'\n',text=True,
                       stdout=subprocess.DEVNULL,check=True)
        complete += has
        key=str(record['kernel_real_dim'])
        histogram[key]=histogram.get(key,0)+1
    seven=json.loads((data/'seven_party.json').read_text())
    header=[seven['id'],7,256,1,1094,2*6**7,930,930,246,930,1,0]
    lines=[' '.join(map(str,header))]
    for b in seven['blocks']:
        assert b['ncols']==256
        lines.append(' '.join(map(str,[b['k'],int(b['self_conj']),1 if b['self_conj'] else 2,
                   b['nullity'],256-b['rank_modp'],b['rank_modp'],b['nullity']])))
    subprocess.run([str(binary)],input='\n'.join(lines)+'\n',text=True,check=True)
print(f"PASS saved N9 catalogue: {len(index)} states, {complete} complete rank transcripts, {len(index)-complete} summary-only")
print('Saved kernel histogram:',histogram)
assert histogram=={'316':211,'317':3}
print('This validates stored ranks and their aggregation. It does not recompute the sector matrices.')
