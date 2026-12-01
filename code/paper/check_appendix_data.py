"""Check the data behind the paper's appendices.

Reads the records in data/paper/ (seeds, AME(11,4), AME(11,30), the parent-label example, the 32 orbits of
AME(13,26), the LP rank certificate, and the five- and seven-level N15 resources), compiles verify_printed.cpp
(C++20 + GMP) and runs it on them. Besides the records, the verifier checks the d = 12 obstruction and the
N = 13 and N = 15 coverage thresholds.
Usage, from the repository root:  python3 code/paper/check_appendix_data.py
"""
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
root = here.parents[1]


def record(name):
    """A data file without its comment lines."""
    return "".join(l for l in (root/"data/paper"/name).read_text().splitlines(True) if not l.startswith("#"))


with tempfile.TemporaryDirectory() as tmp:
    out = Path(tmp)

    def write(name, records):
        (out/name).write_text("\\begin{verbatim}\n"+records+"\\end{verbatim}\n")

    write("appendix_seed_data.tex", record("seeds.txt"))
    write("appendix_d30.tex", record("ame_11_30.txt"))
    write("appendix_parent_tag_chart.tex", record("parent_label_example.txt"))
    write("appendix_orbits.tex", "ORBITS 32\n"+record("orbits_ame_13_26.txt"))
    write("appendix_rank_lp.tex", record("lp_certificate.txt"))
    write("appendix_parent_table.tex", record("ame_11_4.txt"))

    write("appendix_n15_resources.tex", record("seed_15_5_rank5.txt") + record("ame_15_7.txt"))

    binary = out/"verify_printed"
    subprocess.run(["g++", "-std=c++20", "-O2", str(here/"verify_printed.cpp"), "-lgmpxx", "-lgmp",
                    "-o", str(binary)], check=True)
    result = subprocess.run([str(binary), str(out)], capture_output=True, text=True)
    print(result.stdout + result.stderr)
    raise SystemExit(result.returncode)
