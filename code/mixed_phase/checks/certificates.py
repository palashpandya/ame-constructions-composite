"""Exact AME certificate (the constructor's exact cut equations) for every record."""
from __future__ import annotations

from ..certificate import CERT_KEYS, certify
from ..records import load_records
from ..reference import ReferenceMissing, kitamura_record
from .common import FAIL, NOT_RUN, PASS, Result, parse_args, pool, single_thread_env


def _one(rec):
    c = certify(rec)
    stored = rec.get('certificate', {})
    mismatch = [k for k in CERT_KEYS if k in stored and stored[k] != c[k]]
    return rec['id'], c, mismatch


def main():
    args = parse_args(__doc__)
    single_thread_env()
    res = Result('certificates', args)
    for N in (9, 7):
        recs = load_records(N)
        with pool(args.workers) as p:
            rows = p.map(_one, recs, chunksize=4)
        failed = [i for i, c, m in rows if not c['AME_certified']]
        mismatched = [(i, m) for i, c, m in rows if m]
        weights = sorted({c['binary_code_min_weight'] for _, c, _ in rows})
        branks = {}
        for _, c, _ in rows:
            branks[c['B_rank']] = branks.get(c['B_rank'], 0) + 1
        res.part(f'N{N} exact certificates', FAIL if failed or mismatched else PASS,
                 records=len(rows), certified=len(rows) - len(failed), failed=failed,
                 stored_field_mismatches=mismatched,
                 gate_conditions_per_record=rows[0][1]['gate_conditions'],
                 C_full_cut_rank=f"{rows[0][1]['C_full_cut_rank_cuts']}/{rows[0][1]['balanced_cuts']} on every record"
                 if all(c['C_full_cut_rank_cuts'] == c['balanced_cuts'] for _, c, _ in rows) else 'NO',
                 binary_code_min_weights=weights, B_rank_histogram=branks,
                 summary=f'{len(rows) - len(failed)}/{len(rows)} AME certified, 0 gate violations'
                 if not failed else f'{len(failed)} not certified')
    try:
        kit = kitamura_record()
        c = certify(kit)
        res.part('Kitamura AME(9,6) exact certificate', PASS if c['AME_certified'] else FAIL,
                 certificate={k: c[k] for k in CERT_KEYS},
                 summary=f"gate violations {c['gate_violations']}, C full cut rank {c['C_full_cut_rank_cuts']}/126")
    except ReferenceMissing as e:
        res.part('Kitamura AME(9,6) exact certificate', NOT_RUN, summary=str(e))
    return res.finish()


if __name__ == '__main__':
    raise SystemExit(main())
