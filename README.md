# macdonald-staircase-verification

This repository accompanies Ziyang Jiang and Naihuan Jing's manuscript
*Alternating pair product formulas for staircase Macdonald polynomials*.
The five Python scripts reproduce the exact calculations in Appendix B.
The [verification notes](verification-notes.pdf) give the coefficient
extractions, normalizations, and elimination identities in the same order.
Equation numbers below refer to the manuscript.

## Run the verification

Use Python 3.10 or later and SymPy 1.14. From the repository root, run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The runner prints `All 5 exact checks passed.` on success. Each script can also
be run separately and returns a nonzero exit status if a check fails.

## Calculations in Appendix B

| Script | Calculation | Manuscript equations |
|---|---|---|
| [`check_boundary_rows.py`](check_boundary_rows.py) | Second and third branching rows in rank three, the coefficient minor, and the six factors of $B(q,t,Z)$. | (A.13)–(A.15), (A.18)–(A.19), (A.32) |
| [`check_rankfour.py`](check_rankfour.py) | The rank-four target and kernel coefficients, reduction by the rank-three relation, and the scalar obstruction. | (A.8), (A.10), (A.16)–(A.17), (A.21)–(A.23) |
| [`check_quadratic.py`](check_quadratic.py) | Two rank-five Schur residuals, elimination of $X$, the residual at $t=1$, and the endpoint factorization at $qt^3=1$. | (A.24)–(A.29) |
| [`check_cubic.py`](check_cubic.py) | The rank-four Schur residual for the cubic kernel, its remainder, and the two cleared obstructions. | (A.17), (A.23)–(A.25), (A.30)–(A.31) |
| [`check_height.py`](check_height.py) | The resultant at $q=2$, parity after scaling, and the monic gcds at $m=3,5$. | (A.17), (A.32)–(A.33) |

The [LaTeX source](verification-notes.tex) for the notes is self-contained.
