"""Check scripts run by run_all.sh.  Each writes results/<name>.json with a
status of PASS, FAIL or NOT RUN (for parts that need an absent external
reference), and prints a one-line summary.  Run one as
  PYTHONPATH=code python -m mixed_phase.checks.<name> [--full] [--workers N]
"""
