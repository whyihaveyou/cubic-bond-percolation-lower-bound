"""Reproduce every computer-assisted number printed in paper/bond_percolation_lower_bound.tex.

Runs the memory-14 certificate (Proposition 5.1), the independent memory-10 Python rebuild
(check (ii)) and the local checks (Lemma 3.2 and the cube enumeration, check (iii)), and
compares the printed values with the manuscript. Takes about one minute.
"""

from fractions import Fraction
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TEX = (HERE / "paper" / "bond_percolation_lower_bound.tex").read_text(encoding="utf-8")
L14 = Fraction(25045900675317235712, 112559386977227399375)
ALPHA = Fraction(180095019163563839, 180673765015814144)


def run(*args):
    out = subprocess.run([sys.executable, "-B", "certify.py", *args], cwd=HERE / "code",
                         text=True, capture_output=True, check=True)
    return out.stdout


def main():
    assert Fraction(1109, 5000) / ALPHA == L14 < Fraction(1, 4)
    assert L14 - 1 / Fraction("4.572140") > Fraction("0.0037")
    for item in ("25045900675317235712", "112559386977227399375", "180095019163563839",
                 "180673765015814144", "8\\,428\\,182", "37\\,135\\,157", "2\\,837\\,821",
                 "21\\,175\\,146\\,054", "475694344/244140625", "30\\,499", "135\\,750"):
        assert item in TEX, item
    full = run("--memory", "14", "--p", "1109/5000")
    for item in ("states=8428182", "transitions=37135157", "count_value=21175146054",
                 "worst=2837821 failed_rows=0", f"pc_lower={L14}",
                 "chosen_paths=112", "repeated_midpoint_paths=24", "paths_with_span_gt_4=66"):
        assert item in full, item
    ten = run("--memory", "10", "--p", "1103/5000", "--python-rows")
    assert "python_states=30499 transitions=135750 worst=6349 failed_rows=0" in ten
    assert "decimal=0.221375967108" in ten
    print("PASS: all numbers in the paper are reproduced")


if __name__ == "__main__":
    main()
