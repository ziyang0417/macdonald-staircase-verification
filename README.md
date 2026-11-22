# macdonald-staircase-verification

This repository accompanies Ziyang Jiang and Naihuan Jing's manuscript
*Alternating pair product formulas for staircase Macdonald polynomials*.
The five scripts reproduce the exact calculations listed in Appendix B.
[Verification notes](verification-notes.pdf) give the coefficient extractions,
normalizations, and elimination identities with the equation numbers used in
the manuscript.

## Run the verification

Use Python 3.10 or later and SymPy 1.14. From the repository root, run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

The runner executes the checks in Appendix B order and prints
`All 5 exact checks passed.` on success. Each checker also runs independently
and exits with a nonzero status if an identity fails.

| Script | Calculation | Manuscript equations |
|---|---|---|
| `check_boundary_rows.py` | Second and third rank-three branching rows, the third-row coefficient minor, and six factors of the determinant numerator. | (5.13), (5.15)–(5.16), (A.3), (A.5), (A.17) |
| `check_rankfour.py` | Target and kernel coefficients in rank four, and the resulting scalar obstruction. | (5.17)–(5.18), (A.7)–(A.9) |
| `check_quadratic.py` | Two rank-five Schur residuals and their elimination, the residual at $t=1$, and the endpoint factorization at $qt^3=1$. | (A.10)–(A.14) |
| `check_cubic.py` | The rank-four Schur residual and the two polynomial obstructions for cubic kernels. | (A.10), (A.15)–(A.16) |
| `check_height.py` | The resultant at $q=2$, its parity after scaling, and the two polynomial gcds at $m=3,5$. | (A.17)–(A.18) |

The LaTeX source for the notes is [`verification-notes.tex`](verification-notes.tex).
