# Arithmetic Bounds for Linear Programming via Complementary Transfer Operators

**Shuyan Ge and Rujun Jiang** | Working paper | 16 December 2026

[Paper (PDF)](bounds.pdf) | [LaTeX source](paper/bounds.tex) | [BibTeX](citation.bib) | [Arithmetic checker](certificates/round87_pricing/ledger87.py) | [Expected output](expected.txt)

The paper derives **28.70257390** for the full trial schedule. Theorem 2.1 treats indexed access. Theorem 2.2 proposes the same exponent for general linear programming on a fixed number of sequential tapes. The argument allows fallback on every input and uses no conjecture about shorter runs. This AI-assisted working draft has not been independently verified.

## Application to linear programming

For $m$ explicit inequalities and $n$ free variables, consider $\max c^\top x$ subject to $Ax\le b$ over the reals. Write $M=m+1$. The proposed worst-case bound is

$$\widetilde O\left(nM^{1.373}+M^{28.70257390}\right).$$

The sequential model charges exact scalar operations, comparisons, copying, head movements and discrete control. Sections 5–8 develop the feedback and progress bounds. Sections 9–11 give the accelerated pricing, history and transfer arguments. Sections 12–14 construct labels, recover certificates and assemble the proof. Section 15 describes the scope of the calculations.

**Fixed-tape argument.** [Proposition E.6](paper/disclosure.tex) gives a proposed archive bound for all twenty stages under the event and ancestor hypotheses. Two simpler constructions fit 14 and 17 rows. The last three rows use delayed disclosure, with full bins at c7 and S7 and shared coordinates at S5. The archive exponents including construction are 6.995, 6 and 5 respectively. [Section E.4](paper/sequential.tex) covers pivot pullbacks, online comparison summaries, synchronized projector reads, sequential balancing and alignment. The [execution proof](paper/execution.tex) and [composition argument](paper/composition.tex) appear in Sections 14.8 and 14.9. The proposed theorem has no extra success hypothesis. Its mathematical proof remains under review.

[Dependency map and proof audit](paper/audit.md)

For each signed arity $6\le k\le24$ the proposed implementation keeps full comparison bins. Its registration cost of $\widetilde O(N^6)$ fits even at S7. S5 uses compact deterministic witnesses and a five-position winner. Lemma 10.6 accounts for the three ways a signed round can produce a witness.

**Theorem 8.3** gives the calibrated rank integral for all twenty rows. The exact checks reconstruct six gain profiles, test 591,558 scheduled cells, rebuild 11,613 early history entries and 105 later expenses, and certify the seven final moment rates directly at order 8000.

## Which exponent applies?

After the wide-input reduction, $N=O(M)$. The table excludes the common input cost. Each trial schedule uses a per-trial exponent of $24.70257390$.

| Schedule | Exponent in $N$ | Guarantee |
|---|---:|---|
| Fallback with root trial exponent 4 | **28.70257390** | Proposed general-case bound in Theorems 2.1 and 2.2 |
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

Run the [local pricing and history checks](paper/check_interfaces.py) with `python -I -B -X utf8 paper/check_interfaces.py`. Sections 7–10 derive the rank selection, shared record selection, retention and clipped quantile bounds. The checks use supplied profile tables and test finite examples of quantile processing.

Run the additional exact feedback and assignment checks from the repository root.

```console
python -I -B -X utf8 paper/check_feedback.py
python -I -B -X utf8 paper/check_signed.py
python -I -B -X utf8 paper/check_progress.py
python -I -B -X utf8 paper/check_terminal_progress.py
python -I -B -X utf8 certificates/round65_sign/test_auction.py
python -I -B -X utf8 paper/rebuild_marked.py
python -I -B -X utf8 paper/rebuild_suffix.py
python -I -B -X utf8 paper/check_suffix_rates.py
python -I -B -X utf8 paper/check_tapes.py
python -I -B -X utf8 paper/check_disclosure.py
```

The [early history reconstruction](paper/rebuild_marked.py) accepts individual cases `marked`, `base9` and `base12` and may take several minutes per case. The [later expense reconstruction](paper/rebuild_suffix.py) includes the entry margins. The [order-8000 check](paper/check_suffix_rates.py) reads the bands and tests all four state transitions for each successor pair.

The [archive check](paper/check_tapes.py) compares the baseline estimates with all twenty budgets and checks the delayed-disclosure costs and decay inequalities. The [disclosure check](paper/check_disclosure.py) tests finite box, counter and prefix examples. Neither program executes an LP solver on tapes.

Rebuild the paper with `pdflatex paper/bounds.tex` three times from the repository root to resolve cross-references.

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

The analysis builds on Mohammad Hajiaghayi and Danny Mittal, [Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points](https://github.com/TlatoaniHJ/linear-programming-bounds/tree/73884e7a15c983e6c65dac9df0dd232d86292212). [Version 2 on Hexagon](https://hexagonmath.org/2612.00833v2) of their manuscript reports $O((m+1)^{33.15}+(m+n+2)^9)$. Theorem 2.2 of this draft uses their fixed-tape arithmetic conventions and a modified history algorithm. Adapted checker code retains the [upstream MIT notice](THIRD_PARTY_LICENSE.txt).
