# AME states in composite dimensions beyond product constructions

Companion repository for the paper *Absolutely maximally entangled states in composite dimensions beyond product
constructions* by Palash Pandya (Center for Theoretical Physics, Polish Academy of Sciences, Warsaw).

An AME state of N parties with local dimension d is maximally entangled across every balanced bipartition. When d
is composite, the obvious construction is a tensor product of AME states of the prime-power factors, and it fails
whenever one of the factors does not exist. The paper gives two ways around this.

- **Coupling.** A k-uniform mixed state of rank R on r-level systems, combined with an AME state of one more party
  and local dimension q ≥ R, gives an AME state of local dimension rq. Version 2 adds a rank-three six-uniform
  ternary seed at thirteen parties, giving AME(13,3q) for every prime power q ≥ 5 (new cells AME(13,15),
  AME(13,21), AME(13,24)), correlated logical seeds giving AME(13,66) and AME(13,60), and AME(11,12). Together with
  known states this gives AME(11,d) for every d ≥ 7, AME(13,d) for every d ≥ 43, AME(15,d) for every d ≥ 211 and
  AME(17,d) for every d ≥ 1525.
- **Mixed phases.** States whose amplitudes are a binary graph sign times a phase over a finite field, where the
  interference between branches cancels in the sum rather than term by term. This gives an AME(13,26) state in
  closed form over F_13, which no known coupling reaches.

The paper also asks how much freedom such states have: which of the AME(9,6) and AME(7,6) states found by search
are locally inequivalent, which lie on continuous families and which are isolated.

## Contents

- `supplement/`: the supplementary data of version 2 (arXiv:2612.00509v2): the AME(11,12) state with two
  independent tests, the fifteen- and seventeen-party seeds, states and certificates of Appendix H, and
  `coverage.cpp` for the printed ranges. Run `bash supplement/check.sh` (GCC/G++ with C++20 and OpenMP, Python 3).
  The expected output is `supplement/check.log`. See `supplement/README.md`.
- `code/paper/`: exact checks of the new results.
- `data/paper/`: the data records of the appendices (`seeds.txt`, `ame_11_4.txt`, `ame_11_30.txt`,
  `parent_label_example.txt`, `orbits_ame_13_26.txt`, `lp_certificate.txt`, each with a one-line format description,
  and the rank-64 and rank-96 seeds), the explicit AME(13,39), AME(13,87) and
  AME(15,87) states (`states/`), and the outputs of the randomized phase search at (N,d) = (7,10), (9,10), (11,10)
  and (7,18) (`phase_search/`).
- `code/mixed_phase/`, `data/*.jsonl`, `results/`: the mixed-phase constructor and the AME(9,6) and AME(7,6) states,
  with certificates, local-unitary invariants, the tangent screen and the continuous families of Sec. V.
- `code/fullspace/`, `data/fullspace/`: the full-space kernel calculations behind the isolation results.

## Usage

The paper checks need a C++20 compiler and Python 3. The appendix check also needs GMP (`libgmp-dev` on Debian or
Ubuntu).

```bash
# AME(13,26) from its closed formula: all 1716 balanced cuts, exact arithmetic over F_13 (about 1 s)
g++ -std=c++17 -O2 code/paper/check_ame1326.cpp -o check_ame1326 && ./check_ame1326

# seeds, AME(11,4), AME(11,30), parent-label example, the 32 orbits, the LP rank certificate,
# the d = 12 obstruction and the version-1 N = 13 and N = 15 thresholds (a few seconds)
python3 code/paper/check_appendix_data.py

# version 2: AME(11,12), the fifteen- and seventeen-party seeds and states, and the ranges
# d >= 211 (N = 15) and d >= 1525 (N = 17). Expected output: supplement/check.log
bash supplement/check.sh
```

In version 1 the fifteen-party integer bound was d >= 25,804,800. It used a rank-five, seven-uniform five-level seed and a pure seven-level state, both checked on all 6435 cuts by the appendix command. Version 2 lowers the bound to d >= 211 (see `supplement/`).

Each check prints a `PASS` line. The second script reads the records in `data/paper/`.

Further checks, which need NumPy and SciPy from `requirements.txt`:

```bash
python3 code/paper/check_rank_reduced_seeds.py         # rank-64 and rank-96 six-level seeds, every required subset
python3 code/paper/check_remaining_states.py --all     # the 400 further seven-party states (500 in total)
python3 code/fullspace/check.py                        # saved full-space kernel ranks of Sec. V and App. I
python3 code/fullspace/recompute.py N7_s2106_i045 --blocks all --output results/fullspace_N7.json   # about 1 min
```

The full-space records hold complete rank transcripts for 196 of the 214 nine-party states and summaries for the
other 18. `code/fullspace/README.md` explains the conventions and how to recompute any single state.

The Sec. V suite needs Python 3.12 or later:

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
PYTHON=.venv/bin/python ./run_all.sh            # fast suite, about 15 minutes on 4 cores
PYTHON=.venv/bin/python ./run_all.sh --full     # extended mixed-phase suite, several hours
```

Each check writes `results/<check>.json` with PASS, FAIL or NOT RUN. Comparisons with Kitamura's AME(9,6) state
need its `Data.lean` file, which is not redistributed here. `run_all.sh` downloads it from Kitamura's public
repository (`data/reference/fetch_kitamura.py`). Set `MP_NO_FETCH=1` to skip the download and `MP_WORKERS` to
change the number of processes.

## License

Code is under the MIT License (`LICENSE`). Data in `data/` and `results/` are under CC BY 4.0
(`LICENSE-DATA.md`). Please cite the paper when
using this material (`CITATION.cff`).
