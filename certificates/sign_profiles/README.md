# Inputs for the calibrated sign checks

The checker in [check_progress.py](../../paper/check_progress.py) uses the following data from the project calculations.

* The four knot lists give integer endpoints in thousandths. List number `i`, starting at zero, specifies the alternating zero and two anchor for the restricted Bernstein control of index `i`.
* Each line of an A or B square file contains the positive coefficient numerator, anchor count, size of each additional group, required anchor sign word, and the integer function values. The denominator of the coefficient is 10^23. Interleavings are in lexicographic order by the positions of the additional group. Within each interleaving the first sign occupies the least significant bit, with one denoting a positive sign. The two files correspond to the two tilted expectations in Section 9.19.
* The r070, r090 and s104 certificates are from the affine six-draw designs. Their common transition matrix in `bands27.txt` is the 27-row block of the up12 design. The p0 design uses the 79-state data in [nova.row](../round69_pricing/nova.row) and [kernel.json](../related_work/renewal/kernel.json).
* [S7.json](S7.json) and [S5.json](S5.json) record the local test arguments for the fast7 row and the signed5 row with 7,285 branches. The source list contains the original two header lines, the state scales and the transition matrix. For S5 the active branch count, alpha and state targets are the top-level fields. The first field of the original S7 header belongs to the earlier seven-position comparison. The six-position comparison uses the signed coefficients specified in Section 9.16.

[check_terminal_progress.py](../../paper/check_terminal_progress.py) independently reconstructs the four- and five-draw sign and mark controls and compares them with these exact local test arguments. Both scripts use the supplied state masses, expenses, and transfer data. Neither script proves that a recursive LP execution produces these inputs.
