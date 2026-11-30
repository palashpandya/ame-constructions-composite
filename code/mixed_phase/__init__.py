"""Mixed binary/ternary phase constructor for AME(N,6) states, with exact
certificates, exact local-unitary invariants, tangent screens and families.

Modules
  algebra      finite-field linear algebra, cut ranks, the exact PhaseGate
  constructor  the blind certifying constructor (propose)
  records      loading the packaged state records, dense state vectors
  certificate  exact AME certificate of a record
  dense        dense reduced-density-matrix and realignment checks
  invariants   exact phase-replica evaluator of the realignment purity J
  tangent      exact integer tangent Jacobian at a flat phase state
  families     Ising-edge family certificates and exact Laurent invariants
  reference    external reference states (Kitamura AME(9,6), Shi et al. AME(7,6))
  checks       the scripts driven by run_all.sh
"""
__version__ = '0.1.0'
