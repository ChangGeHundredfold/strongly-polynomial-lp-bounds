# Arithmetic Bounds for Linear Programming via Complementary Transfer Operators

**Shuyan Ge and Rujun Jiang** | Working paper | 16 December 2026

[Paper (PDF)](bounds.pdf) | [LaTeX source](paper/bounds.tex) | [BibTeX](citation.bib) | [Arithmetic checker](certificates/round87_pricing/ledger87.py) | [Expected output](expected.txt)

The paper proves a product inequality for complementary binary records and derives **28.70257390** for the full trial schedule. This calculation allows fallback on every input. It requires no conjecture about shorter runs.

## Application to linear programming

For $m$ explicit inequalities and $n$ free variables, consider $\max c^\top x$ subject to $Ax\le b$ over the reals. Write $M=m+1$. Under the algorithmic hypotheses of Section 5, the general-case bound is

$$\widetilde O\left(nM^{1.373}+M^{28.70257390}\right).$$

The exponent counts exact scalar operations with short-address access. Sections 6-8 prove the reduction to signature searches, the local mass update and a deterministic majority criterion. Applying the criterion to the complete search still requires the pricing, history and implementation bounds specified in Sections 5 and 12. The numerical checks alone cannot establish a strongly polynomial LP theorem.

[Proof status and remaining obligations](paper/audit.md)

Sections 9.10-9.15 derive an accelerated signed pricing algorithm for correlated tables under explicit input conditions. For each signed arity $7\le k\le24$ the search, including selection and filling, costs $\widetilde O(N^k)$ indexed scalar operations. The seven-position case uses compressed comparison endpoints. Section 9.16 handles the signed six-position auxiliary score of S7 and the scaled winner of S5.

**Theorem 9.11** derives the calibrated rank integral for all twenty rows under the nominal local reference assumptions. The exact checks reconstruct six gain profiles and test 591,558 scheduled cells. The general LP claim remains conditional on consistent label decoding, the history transport and expense bounds, and end-to-end implementation costs.

## Which exponent applies?

After the wide-input reduction, $N=O(M)$. The table excludes the common input cost. Each trial schedule uses a per-trial exponent of $24.70257390$.

| Schedule | Exponent in $N$ | Guarantee |
|---|---:|---|
| Fallback with root trial exponent 4 | **28.70257390** | Conditional general-case bound |
| Root trial exponent 3 | 27.70257390 | Execution cost only |
| Root trial exponent 2.29 | 26.99257390 | Execution cost only |
| Root trial exponent 2 | 26.70257390 | Execution cost only |
| Separate short tree | 26 | Execution cost only |

A failed certificate check triggers the fallback. The short runs still lack a proof of universal success. For the trial schedules, reducing the exponent below 27 requires a root trial exponent strictly below 2.29742610 and a bound on the loss from uncovered bits that preserves majority correctness.

## Reproduce the calculation

Run from the repository root with Python 3.12 and its standard library. Keep assertions enabled.

~~~sh
python -I -B -X utf8 certificates/round87_pricing/ledger87.py
~~~

Compare the output with [expected.txt](expected.txt). The final line begins with `PASS: arithmetic only`. The [transfer checker](certificates/related_work/cascade/priced.py) evaluates two 79-by-79 witnesses. The [schedule calculation](certificates/related_work/clockwork/ledger.py) tests the strict growth inequality before the final script compares operation counts. The numbered directories preserve the import paths of the research scripts. Only the fixed-certificate verification path is packaged. This repository does not implement an LP solver.

Run the [twenty-stage check](paper/schedule.py) with `python -I -B -X utf8 paper/schedule.py` to compare the typeset table with the exact rate data and check both adjacent exponents.

Run the [local pricing and history checks](paper/check_interfaces.py) with `python -I -B -X utf8 paper/check_interfaces.py`. Sections 9-11 derive the rank selection, shared record selection, retention and clipped quantile bounds. The checks use supplied profile tables and test finite examples of quantile processing.

Run the additional exact feedback and assignment checks from the repository root.

```console
python -I -B -X utf8 paper/check_feedback.py
python -I -B -X utf8 paper/check_signed.py
python -I -B -X utf8 paper/check_progress.py
python -I -B -X utf8 paper/check_terminal_progress.py
python -I -B -X utf8 certificates/round65_sign/test_auction.py
```

Rebuild the paper with `pdflatex paper/bounds.tex` three times from the repository root to resolve the contents and references.

## How to cite

Shuyan Ge and Rujun Jiang. *Arithmetic Bounds for Linear Programming via Complementary Transfer Operators*. Working paper, December 2026. [Download BibTeX](citation.bib).

```bibtex
@misc{ge2026arithmetic,
  author = {Ge, Shuyan and Jiang, Rujun},
  title = {Arithmetic Bounds for Linear Programming via Complementary Transfer Operators},
  year = {2026},
  month = dec,
  note = {Working paper, December 16, 2026},
  url = {https://github.com/ChangGeHundredfold/strongly-polynomial-lp-bounds/blob/main/bounds.pdf}
}
```

## Prior work and attribution

The analysis builds on Mohammad Hajiaghayi and Danny Mittal, [Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points](https://github.com/TlatoaniHJ/linear-programming-bounds/tree/73884e7a15c983e6c65dac9df0dd232d86292212). [Version 2 on Hexagon](https://hexagonmath.org/2612.00833v2) of their manuscript reports $O((m+1)^{33.15}+(m+n+2)^9)$. The new archive operations rely on indexed access, so a comparison in their fixed-tape model requires a separate simulation. Adapted checker code retains the [upstream MIT notice](THIRD_PARTY_LICENSE.txt).
