# A computer-assisted lower bound for the bond percolation threshold of the cubic lattice

This repository contains the manuscript and the complete code for the theorem

$$
p_c^{\mathrm{bond}}(\mathbb Z^3)\ \ge\ L_{14}=\frac{25045900675317235712}{112559386977227399375}=0.2225127672\ldots
$$

for nearest-neighbour Bernoulli bond percolation on the simple cubic lattice.

## Contents

| Path | Description |
|---|---|
| `paper/bond_percolation_lower_bound.tex` | Manuscript (Electronic Communications in Probability format, class `ejpecp`) |
| `paper/bond_percolation_lower_bound.pdf` | Compiled manuscript |
| `paper/fig_local_constraints.pdf` | Figure 1 |
| `code/certify.py` | Builds the transfer matrix, rounds the weights, runs the exact row check (Proposition 5.1), and the local checks of Lemma 3.2 and the cube enumeration |
| `code/geometry.py` | Chords, turns, detours, charges and the reduction modulo lattice symmetries (Sections 3 and 4) |
| `code/row_check.cpp` | C++17 program that enumerates the states and checks every row in exact integer arithmetic |
| `code/make_figure.py` | Draws Figure 1 (needs `matplotlib`) |
| `verify_paper.py` | Reruns all checks and compares the output with the numbers printed in the paper |

## Requirements

* Python 3.8 or later (standard library only, except `matplotlib` for the figure)
* A C++17 compiler available as `c++` (GCC or Clang)

## Reproducing the theorem

```sh
cd code
python3 certify.py --memory 14 --p 1109/5000
```

The run takes about 15 seconds on a laptop and ends with

```text
memory=14 states=8428182 transitions=37135157
count_n=15 count_value=21175146054
row_test=midpoints numerator=180095019163563839 denominator=180673765015814144 worst=2837821 failed_rows=0
alpha=180095019163563839/180673765015814144 pc_lower=25045900675317235712/112559386977227399375 decimal=0.222512767241567
```

The line `count_value` is the number of 15-step self-avoiding walks on the cubic lattice, which the unweighted matrix must reproduce. The line `row_test` gives the exact contraction factor $\alpha_{14}$, and `pc_lower` $=p_0/\alpha_{14}$ is the bound of the theorem.

Further checks:

```sh
python3 certify.py --local-only                                      # Lemma 3.2 and the cube enumeration
python3 certify.py --memory 10 --p 1103/5000 --python-rows --sanitize  # independent Python rebuild, sanitised C++
cd .. && python3 verify_paper.py                                     # everything, compared with the manuscript
```

## How the certificate works

1. Every weight $w(p_0;k,t,s)$ of equation (4.2) is rounded up to the grid $2^{-32}$. Since the weights may involve $\sqrt F$, the rounding compares squares of integers with exact rationals.
2. `row_check.cpp` enumerates all states reachable from the empty word, forms the integer matrix $D$, builds a positive integer vector $h$ by power iteration, and checks $(Dh)_u\le 2^{32}\alpha_{14}h_u$ for every row $u$ with integer cross-multiplication.
3. With all weights equal to one, the same program reproduces the self-avoiding-walk counts $c_n$, $n\le m+1$.

The power iteration only selects the vector $h$; the theorem rests on the final exact row check.

## License

The code is released under the MIT License (see `LICENSE`).
