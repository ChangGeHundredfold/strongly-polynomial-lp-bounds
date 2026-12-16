# Proof audit for the quartic schedule

Theorem 3 on page 6 of the [working paper](../bounds.pdf) states the proposed indexed arithmetic bound for general LP. The draft now gives an argument for each former execution hypothesis. The result is under review. The numerical assertions check finite data and have a narrower scope than the theorem.

## Reading backwards from Theorem 3

| Required conclusion | Argument in this repository | What the argument uses |
|---|---|---|
| Exact optimum, infeasibility certificate or ray | [Section 6](recovery.tex), [Appendix A](proofs.tex) | Eventual signatures of the skew lift, linear elimination and LP duality |
| Correct signature at every position | [Lemma 8.1](majority.tex), [Appendix H](carry.tex) | A fixed measure on names, a positive gap, an upper bound across epochs and the signs of the root middle prices |
| Uniformly small leaf deficit | [Section 8](leaf.tex), [Appendix E](price.tex), [Theorem K.1](suffix_rates.tex) | The first maximizing slot is fixed before conditioning. The public words use no analysis ranks. Proposition 2 gives strict growth. |
| Positive gap before the leaf deficit | [Lemma J.1](joins.tex), [ordinary calls](ordinary.tex) | The same rank selection pays the failure and success terms. Frames repeat lower runs with fixed entrance data. |
| Charges on executed child measures | [Section 10](caps.tex), [early expenses](expenses.tex), [last seven rows](suffix.tex) | Persistent names, one pivot birth, pointwise maxima before projection, marked positive parts and affine exit floors |
| Calibrated local gain | [Section 9.17](calibration.tex), [9.18](signbound.tex), [Theorem 9.11](markloss.tex) | Independent nominal draws at a fixed history, deterministic marks, coupled signs and the row-specific maximum mark multiplier |
| Price or correction with the required mean | [Theorem 9.4](feedback.tex), [Lemma M.1](events.tex), [Lemma N.1](rounds.tex) | Full bins for all signed rows, one comparison distribution per attempt, rounded auxiliary updates and a deterministic witness at S5 |
| Access to the actual law and affordable replay | [Section 11](implementation.tex), [Theorem L.1](blocks.tex) | Old gaps, current block cuts, deferred registration, prefix rollback and a single widening at epoch end |
| Consistent demands at every completed price | [Theorem F.1](labels.tex), [Appendix G](lattice.tex) | A common comparison encoding, adaptive cofactor lists, exclusion on rejection and the short list of ratio proxies |
| Cost of the complete schedule | [Sections 3–5](bounds.tex), [data](rows.tex) | The quartic trial count, indexed access, setup, event service and remapping. Every shorter run may fail. |

## Prior results used

The reference is Hajiaghayi and Mittal, [Version 2](https://hexagonmath.org/2612.00833v2), at the source revision cited in the paper. The named results identify exactly which parts are imported.

* [Calibration for every compatible scaling](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/main.tex#L1520) gives the dyadic basis once the list inequalities hold. Appendices F–G supply the lists and the new service bound.
* [Leading data, Compressed logarithms and Moving an integer comparison](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/lp_search.tex#L283) supply symbolic minor bounds, sign preservation and endpoint transport. Appendix B changes the center computation.
* [Oriented lists and Coupled signs](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/progress.tex#L57) apply after checking label consistency. Appendix J repeats the boundary accounting with integrated errors.
* [Cartesian descriptors and grid posting](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/experts.tex#L67) are specialized to single-sign supported tuples and the indexed implementation.
* [Simultaneous selection](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/pricing.tex) is used for the winner oracle. The [two-winner proof](selection.tex) handles signed ranks.

## Checks and corrections

| ID | Location | Severity | Type | Issue | Resolution in this draft |
|---|---|---|---|---|---|
| F1 | §9.17, F | major | Range | Historical offsets can make a posting larger than 4R. | The ancestor recurrence bounds the integer length by a constant times the encoding length. |
| H1 | H, L | major | Transport | Re-encoding additive tuples only would lose the product-gap mass estimate. | Keep independent integer axes for all guesses and transfer the supported points. |
| I1 | I, second offset | major | Inequality | The low multiplier can exceed the left-endpoint value when the high mass is smaller than the band minimum. | Split independently with the same conditional mean and use Jensen before the binomial estimate. |
| J1 | J, M | major | Voting | A label at an arbitrary nonmaximizing slot need not certify failure. | Vote using the scalar sign, with zero negative. A wrong vote forces strict failure. |
| L1 | L | major | Replay | Discounting a completed return can break the affine floor. | Put the discount inside the outer affine exit. Replay the active stack and widen after the last read. |
| M1 | M | major | Height | Exact recursive normalization can feed growing denominators into later weights. | Round only auxiliary scores. The row regret bound after rounding is at most 9/4 times the tolerance. |
| N1 | N | major | Joint guarantee | A moving comparator or a test only on selected rows would not prove the correction. | Use common feasible-bin representatives for signed rows, test the full law and bound each of the three filled inequalities separately. |

## Scope of verification

Run the eleven commands in Section 12.1. The three early cases each contain 49 × 79 entries. The five later vectors contain 3 × 27 + 2 × 12 entries and cover seven rows through two smaller probe counts. The 591,558 gain cells exclude the comparison row of arity 25. The final seven rate tests use order 8000 directly. The growth margin at the stated exponent is exactly 776144037 / 2000000000000000000. The adjacent lower grid point has negative margin.

The local research sources for the adapted arguments include rounds 10, 12, 20, 21 and 73 on labels, rounds 53–56, 65–66 and 71–72 on expenses and moments, and the cascade, clockwork and soft-jump analyses on transfer and history. The public reproduction commands use only the files included here.

The proof review is internal. In particular, the adaptive lattice service, the continuous measure bounds in Appendix I and the nested execution in Appendices L–N have no independent proof certificate. The finite checks do not run a general LP solver. Fixed-tape simulation and universal success of the shorter schedules remain open.
