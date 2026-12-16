# Proof audit for the quartic schedule

[Theorem 2.1](model.tex) on page 3 of the [paper](../bounds.pdf) proposes an indexed arithmetic bound for general LP. [Section 14](conclusion.tex) assembles the argument. The transfer and cost calculations can be reproduced separately. The full indexed proof remains under author review. The corresponding fixed-tape bound is open.

## Reading backwards from the output

Each row identifies a proof obligation and the part of the argument to inspect. A finite check applies only to the indicated numerical part. This is an internal review, with no independent certification of the universal statements.

| Result | Obligation | Argument and scope |
|---|---|---|
| 13.1, 13.2 | Recover all three exact LP outputs | [Image reduction](reduction.tex) preserves the objective and constraint image even at deficient rank. [Skew lift](recovery.tex) and the three feasibility tests use a correct signature. |
| 14.1 | Obtain simultaneous correct votes | [Majority](majority.tex) compares upper and lower bounds for each position using the same completed trials. Interruptions consume proxies and cast no vote. |
| 12.1, 12.2, A.1 | Maintain consistent labels | [Label service](labels.tex), [lattice comparisons](lattice.tex) and [center](center.tex) require common scaling, exclusion on rejection and bounded heights over adaptive prefixes. Column lookup is indexed. |
| 11.4 | Turn local bounds into uniform leaf control | [Composition](suffix_rates.tex) uses a single public price and [a fixed maximizing slot](leaf.tex) before rank integration. The order-8000 checks cover the final seven rows. |
| 11.1, 11.2, 11.3 | Control arbitrary complementary histories | [Positive operators](product.tex) propagate both orders. [Price selection](price.tex) uses monotonicity. [Schedule](schedule.tex) uses strict growth at the upper grid point. |
| 7.1, 7.2, 7.3 | Preserve mass and a positive root gap | [Updates](transition.tex) use prefix bounds. [Rank allocation](ranks.tex) pays success and failure with the same selection. [Boundary repetitions](joins.tex) use the [ordinary implication](ordinary.tex) with fixed entrance data. |
| 8.1, 8.2, 8.3 | Integrate the pointwise gain | [Coupling](coupling.tex), [calibration](calibration.tex), [signs](signbound.tex) and [marks](markloss.tex) use independent nominal draws at each fixed history. The finite sweep checks row constants. |
| 10.1, 10.2, 10.3 | Preserve reference mass across encodings | [Covering](transfer.tex) counts multiplicities. [Clipping](implementation.tex) includes atoms. [Transport](carry.tex) retains a Cartesian grid. [Caps](caps.tex), [early expenses](expenses.tex) and [later expenses](suffix.tex) require persistent names and one pivot birth. |
| 10.4, 10.5, 10.6 | Pay for actual transcript and replay | [Blocks](blocks.tex) freeze old gaps. [Events](events.tex) round auxiliary scores. [Rounds](rounds.tex) enforce simultaneous tests under one comparator. This induction is outside the finite sweeps. |
| 6.1, 6.2 | Obtain price or correction | [Menu](witness.tex) and [feedback](feedback.tex) require publication before the update, positivity, bounded precision and the product comparison. |
| 9.1, 9.2, 9.3 | Validate the signed search | [Exchange](exchange.tex), [trajectory](trajectory.tex), [descent](descent.tex) and [alignment](alignment.tex) require fixed bins and a fixed trajectory before fresh draws. Small tests cover examples only. |
| 9.4, 9.5, 9.6 | Accelerate without losing the joint guarantee | [Selection](selection.tex) controls switch tests. [Fill](fill.tex) returns to full rows. [Compact pricing](compact.tex) and the [winner oracle](terminal.tex) distinguish the terminal cases. |
| E.1, E.2, E.3 | Charge sequential access | [Appendix E](tapes.tex) gives component bounds. The shorter archive changes virtual priors and requires the ancestor caps. Neither archive estimate covers arbitrary adaptive requests. |

## Prior results used

The reference is Hajiaghayi and Mittal, [Version 2](https://hexagonmath.org/2612.00833v2), at the source revision cited in the paper. The named results identify exactly which parts are imported.

* [Calibration for every compatible scaling](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/main.tex#L1520) gives the dyadic basis once the list inequalities hold. Section 12 supply the lists and the new service bound.
* [Leading data, Compressed logarithms and Moving an integer comparison](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/lp_search.tex#L283) supply symbolic minor bounds, sign preservation and endpoint transport. Appendix A changes the center computation.
* [Oriented lists and Coupled signs](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/progress.tex#L57) apply after checking label consistency. Section 7.8 repeats the boundary accounting with integrated errors.
* [Cartesian descriptors and grid posting](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/experts.tex#L67) are specialized to single-sign supported tuples and the indexed implementation.
* [Simultaneous selection](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/pricing.tex) is used for the winner oracle. The [two-winner proof](selection.tex) handles signed ranks.

## Checks and corrections

| ID | Location | Severity | Type | Issue | Resolution in this draft |
|---|---|---|---|---|---|
| F1 | 8.3, 12 | major | Range | Historical offsets can make a posting larger than 4R. | The ancestor recurrence bounds the integer length by a constant times the encoding length. |
| H1 | 10.13, 10.16 | major | Transport | Re-encoding additive tuples only would lose the product-gap mass estimate. | Keep independent integer axes for all guesses and transfer the supported points. |
| I1 | 10.14, second offset | major | Inequality | The low multiplier can exceed the left-endpoint value when the high mass is smaller than the band minimum. | Split independently with the same conditional mean and use Jensen before the binomial estimate. |
| J1 | 7.8, 10.17 | major | Voting | A label at an arbitrary nonmaximizing slot need not certify failure. | Vote using the scalar sign, with zero negative. A wrong vote forces strict failure. |
| L1 | 10.16 | major | Replay | Discounting a completed return can break the affine floor. | Put the discount inside the outer affine exit. Replay the active stack and widen after the last read. |
| M1 | 10.17 | major | Height | Exact recursive normalization can feed growing denominators into later weights. | Round only auxiliary scores. The row regret bound after rounding is at most 9/4 times the tolerance. |
| N1 | 10.18 | major | Joint guarantee | A moving comparator or a test only on selected rows would not prove the correction. | Use common feasible-bin representatives for signed rows, test the full law and bound each of the three filled inequalities separately. |

## Open obligations for fixed tapes

| ID | Location | Severity | Type | Issue | Needed closure |
|---|---|---|---|---|---|
| T1 | E.2–E.3 | Blocks the same-model claim | Archive | The revised upper estimate 7.1325 exceeds 7.0000002, 6.0000002 and 5.0000002. | Give a cheaper construction or a valid amortization. These estimates are not lower bounds. |
| T2 | 10.16, E.3 | Blocks the same-model claim | Batch size | Pulling bins back through distinct pivot prices may increase requests per direction. | Count all requests after grouping and charge each dependent batch. |
| T3 | 12, E.4 | Blocks the same-model claim | Online access | A dense projector scan costs degree six per price at S5. | Implement adaptive column reads or a different update within the budget. |
| T4 | 9, E.4 | Blocks the same-model claim | Search | Heaps and graph traversals depend on earlier answers. | Supply sequential algorithms preserving choices or reprove their guarantees. |

## Scope of verification

Run the twelve commands in Section 15.1. The three early cases each contain 49 × 79 entries. The five later vectors contain 3 × 27 + 2 × 12 entries and cover seven rows through two smaller probe counts. The 591,558 gain cells exclude the comparison row of arity 25. The final seven rate tests use order 8000 directly. The growth margin at the stated exponent is exactly 776144037 / 2000000000000000000. The adjacent lower grid point has negative margin.

The local research sources for the adapted arguments include rounds 10, 12, 20, 21 and 73 on labels, rounds 53–56, 65–66 and 71–72 on expenses and moments, and the cascade, clockwork and soft-jump analyses on transfer and history. The public reproduction commands use only the files included here.

The proof review is internal. In particular, the adaptive lattice service, the continuous measure bounds in Section 10.14 and the nested execution in Sections 10.16–10.18 have no independent proof certificate. The finite checks do not run a general LP solver. Fixed-tape simulation and universal success of the shorter schedules remain open.
