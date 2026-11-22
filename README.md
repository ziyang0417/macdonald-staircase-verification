# Exact verification for Mac_V6.2

Use Python 3.10 or later and SymPy 1.14. From this directory, run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

Each checker also runs independently and returns a nonzero exit status
if an identity fails. Appendix B lists the corresponding formulas in the
article. The accompanying `verification-notes.pdf` gives the coefficient
extractions, normalizations, and elimination identities.

| Script | Calculation |
|---|---|
| `check_boundary_rows.py` | The second and third rank-three branching rows, the factored third-row coefficient, and the six candidate factors in the determinant numerator. |
| `check_rankfour.py` | The rank-four Schur coefficients of the target and kernel, and the scalar obstruction they imply. |
| `check_quadratic.py` | The common factor in the rank-five Schur coefficients, the two residual cubics and their elimination, the residual at $t=1$, and the kernel endpoints at $qt^3=1$. |
| `check_cubic.py` | The rank-four Schur residual and the polynomial obstructions for cubic kernels. |
| `check_height.py` | The higher-height resultant at $q=2$, its parity after scaling, and the common factors at the two remaining heights. |
