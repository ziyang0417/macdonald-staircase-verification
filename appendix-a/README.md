# Staircase Macdonald polynomials · Appendix A

Supplementary code for *Alternating pair product formulas for staircase Macdonald polynomials* by Ziyang Jiang and Naihuan Jing.

[`verify.py`](verify.py) reproduces the algebra in the joint proof of Propositions 5.1 and 5.2. It also checks the sharpness example in Theorem 1.2. All calculations use exact integers or rational functions. The script takes no input data and runs offline once SymPy is installed.

## Run

Use Python 3.10 or later. From the directory containing this README, run

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
```

A successful run ends with `PASS 8/8 groups`. See [the sample output](example-output.txt). A failed check returns a nonzero exit status, including under `python3 -O`.

```sh
python3 verify.py --appendix          # Six symbolic groups for Appendix A
python3 verify.py --list              # List the groups
python3 verify.py quadratic m2 higher # Select the eliminations in Steps 5 and 6
python3 verify.py --dump algebra      # Run all groups and export 28 expressions
python3 test_verify.py -v             # Four optional cross-checks
```

The main script is self-contained. Only `verify.py` and SymPy 1.14.0 are needed to reproduce the calculations. On Windows, replace `python3` with `py`.

## Where to find each calculation

| Appendix A | Group | Calculation |
|---|---|---|
| Step 1 | `branching` | Horizontal-strip weights, Pieri recurrence and convolution through $R_3$. The first two rows give $\alpha,\delta,H$ in (A.1). |
| Step 2 | `identities` | The six orderings in (4.2) and both remainders in (A.2). |
| Step 3 | `branching` | The full third-row decomposition, the determinant sign, $E$ and the six factors of $\mathcal B$. |
| Step 4 | `identities`, `four` | Reversal, even products, constant terms, four contributions to $\mathcal H_{111}$ and the formula for $J$. |
| Step 5 | `quadratic` | Three reduced numerators when $\bar W=0$, two resultants, their gcd, the specialized roots and kernel recovery. |
| Step 6 | `m2`, `higher` | The $m=2$ gcd, the full resultant $S(q,Z)$, positivity after shifting, and the final gcds for $m=3,5$. |

The two other groups have different purposes.

- `intro` expands the alternant in the Schur basis. It checks all coefficients at $N=2,3,4$ in the sharpness example and the residual $-36/11$ at $s_{(3,3,2,1,1)}$ for $N=5$. It also checks both orientations of the kernel at $qt^3=1$ in rank three.
- `samples` gives extra **finite** checks. These compare branching with monomial eigenvectors at $m=1,\ldots,5$, test the odd branch at $q=3$ for $m=3,5,\ldots,25$, multiply truncated series at a rational point and check both exceptional kernels, Pfaffians and endpoint coefficients at $t=2$ through rank six. General arguments, including regularity and exclusion of curves, are given in the paper.

## Reading the eliminations

In the code, `r` denotes $r_1$ and `H` alone is the scalar from (A.1). Suffixes `4`, `5` and `star` correspond to $111,1111,1221$, respectively. Uppercase `H` with a suffix denotes a coefficient sum $\mathcal H_\nu$. Its lowercase counterpart denotes the reduced numerator $h_\nu$ up to a nonzero rational scalar.

**Step 5.** The degrees in $U$ are $2,6,6$. The common factor of the two resultants, up to a nonzero scalar, is

$$
q^{10}(q-\tau)^7(\tau-1)(\tau+1)^9(q\tau^2-1)^{14}(q\tau^3-1)^2.
$$

Dividing the first resultant by this gcd and $(\tau+1)^2$ leaves the cofactor in `extra_1111.txt`. The code checks its bidegree $(15,21)$ in $(q,\tau)$ and coprimality with the second resultant. This identifies the extra factor excluded by the $1221$ equation.

**Step 6.** For $m=2$ the substitution $Z=q^2$ precedes reduction. For $m\ge3$ the calculation keeps $Z$ independent. The program computes $S(q,Z)$ by multiplicativity over the six factors of $\mathcal B$ and checks $S(2,Z)$ by a separate resultant after specialization. It checks $S(2,8)=0$ and the positivity of all 90 coefficients of $S(2,16+Z)/(Z-16)^3$ by exact division.

## Exported expressions

`--dump DIR` writes UTF-8 files with `*` for multiplication and `**` for powers. Choose a new directory or reuse one containing identical output. The program leaves differing existing files untouched. The files play no role in the calculations.

| Group | Exported files (each with extension `.txt`) |
|---|---|
| `branching` | `alpha`, `delta`, `H`, `E`, `B` |
| `four` | `H4_general`, `J_general` |
| `quadratic` | `H4_W0`, `H5_W0`, `Hstar_W0`, `h4`, `h5`, `hstar`, `Res45`, `Res4star`, `resultant_gcd`, `extra_1111`, `gcd_tau1`, `gcd_wheel` |
| `m2` | `H4_m2`, `H5_m2`, `gcd_m2` |
| `higher` | `P`, `S`, `S_at_2`, `S_at_2_shifted_quotient`, `gcd_m3_in_Qqt`, `gcd_m5_in_Qqt` |

Here `P` is the reduced numerator of $J$ with $Z$ independent. The last two files retain the polynomial content in $q$. Over $\mathbb Q(q)[t]$ the corresponding monic gcds are $t-q^{-1}$ and $t-q^{-2}$.

## Cross-checks

[`test_verify.py`](test_verify.py) expands the symmetrized products and shifted factors directly for all $8+16+36=60$ pairs of coefficient inputs. It compares the two quadratic-remainder resultants with SymPy's general resultant algorithm. It also checks the normalizers at $d=0$ and at a free parameter and evaluates the two sharpness residuals at $d+d^{-1}=2/3$.
