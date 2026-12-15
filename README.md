# Conditional complexity bounds for general linear programming

**Zhongshan Wang · Research note · 15 December 2026**

[Read the two-page note](bounds.pdf) · [LaTeX source](paper/bounds.tex) · [Arithmetic checker](certificates/round87_pricing/ledger87.py) · [Expected output](expected.txt)

For $m$ explicit inequalities and $n$ free variables, consider $\max c^\top x$ subject to $Ax\le b$ over the reals. Write $M=m+1$. The best **conditional general-case estimate in this project** is

$$\widetilde O\left(nM^{1.373}+M^{28.70257390}\right).$$

The exponent counts exact scalar operations with short-address access. It assumes the LP reduction, calibration, pricing, history transfer, majority and certificate recovery arguments. Their full proofs remain outside this release. The numerical checks alone cannot establish a strongly polynomial LP theorem.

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

Rebuild the note with `pdflatex paper/bounds.tex` from the repository root.

## Prior work and attribution

The analysis builds on Mohammad Hajiaghayi and Danny Mittal, [Explicit Polynomial Bounds for Linear Programming and Maximum-Norm Fixed Points](https://github.com/TlatoaniHJ/linear-programming-bounds/tree/73884e7a15c983e6c65dac9df0dd232d86292212). Their v2 manuscript reports $O((m+1)^{33.15}+(m+n+2)^9)$. The new archive operations rely on indexed access, so a comparison in their fixed-tape model requires a separate simulation. Adapted checker code retains the [upstream MIT notice](THIRD_PARTY_LICENSE.txt).

## 中文摘要

本项目目前对一般线性规划给出的条件性复杂度指数为 **28.70257390**。该结果依赖上游归约、定价、历史传递、多数表决与证书恢复等论证。短树指数 26 和二次根试验指数 26.70257390 只描述执行费用，尚未证明最坏情形下可以跳过后备算法。仓库中的程序复核数值证书及费用计算，未验证完整求解算法。
