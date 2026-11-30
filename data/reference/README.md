# External reference states

Nothing in this directory redistributes third-party data. The licence notes in
`LICENSE-DATA.md` at the repository root apply.

## Kitamura, AME(9,6) (not redistributed)

- Source: <https://github.com/KitaKen1/ame-9-6-lean>, file `lean/AME96/Data.lean`,
  commit `500ee827dffbeed9bb2ed502adcd6690943a7463`.
- SHA256 of `Data.lean`: `4306ade27cfe3464d086793dab96eb24814e5eef6173d1ec93eb94cc47a1719d`.
- `fetch_kitamura.py` downloads the file, checks the SHA256, parses the matrices
  G (over F2) and B, H, C (over F3), and stores it as `kitamura/Data.lean`. That
  directory is gitignored. Use `--from FILE` to install a local copy offline.
- The state uses the same convention as our records:
  psi(x,y) = 6^(-9/2) (-1)^q_G(x) w^(q_C(y) + x^T B y + q_H(x)), with q_M(v) = sum_{i<j} M_ij v_i v_j.
- If the file is absent, every comparison that needs it reports **NOT RUN**, never
  PASS. These are the Kitamura certificate, its tangent rigidity, its mean J, the
  LU separations from it, and the family-versus-Kitamura bounds. `run_all.sh` tries
  to fetch it first. A failed fetch (for example, no network) is not an error.

## Shi, Zhang, Zhao and Li, AME(7,6) (rebuilt from formula)

`code/mixed_phase/reference.py:shi_state` rebuilds the state from its published
formula, as written in Hontarenko and Życzkowski, arXiv:2610.17170v1, App. D,
Eqs. (71)–(73). It is a two-branch Steane-coset state with the ternary graph Gamma
equal to the complement of the 7-cycle and c = (1,2,1,0,0,0,0). No data file is used.
