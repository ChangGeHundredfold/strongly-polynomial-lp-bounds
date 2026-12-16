# Proof audit for the quartic schedule

[Theorems 2.1 and 2.2](bounds.tex#L108) on page 3 of the [paper](../bounds.pdf) state the same exponent for indexed and fixed-tape arithmetic. [Section 14.7](main_proof.tex#L207) treats the indexed implementation. [Section 14.8](main_proof.tex#L248) specifies a different physical execution for sequential tapes. [Section 14.9](main_proof.tex#L434) gives the general LP proof for the latter. Neither statement assumes success of a shortened schedule. AI tools assisted with the proof. No independent verification of the complete theorem is claimed.

## Reading backwards from the output

Each row identifies a proof obligation and the part of the argument to inspect. A finite check applies only to the indicated numerical part. This is an internal review, with no independent certification of the universal statements.

| Result | Obligation | Argument and scope |
|---|---|---|
| 13.1, 13.2 | Recover all three exact LP outputs | [Image reduction](labels_and_recovery.tex#L564) preserves the objective and constraint image even at deficient rank. [Skew lift](labels_and_recovery.tex#L613) and the three feasibility tests use a correct signature. |
| 14.1 | Obtain simultaneous correct votes | [Majority](main_proof.tex#L2) compares upper and lower bounds for each position using the same completed trials. Interruptions consume proxies and cast no vote. |
| 12.1, 12.2, A.1 | Maintain consistent labels | [Label service](labels_and_recovery.tex#L2), [lattice comparisons](labels_and_recovery.tex#L210) and [center](appendices.tex#L1) require common scaling, exclusion on rejection and bounded heights over adaptive prefixes. The first implementation uses indexed columns. Section E.4 synchronizes requests within one physical price. |
| 11.4 | Turn local bounds into uniform leaf control | [Composition](operators.tex#L156) uses a single public price and [a fixed maximizing slot](main_proof.tex#L66) before rank integration. The order-8000 checks cover the final seven rows. |
| 11.1, 11.2, 11.3 | Control arbitrary complementary histories | [Positive operators](operators.tex#L2) propagate both orders. [Price selection](operators.tex#L99) uses monotonicity. [Schedule](operators.tex#L55) uses strict growth at the upper grid point. |
| 7.1, 7.2, 7.3 | Preserve mass and a positive root gap | [Updates](transition.tex#L1) use prefix bounds. [Rank allocation](progress.tex#L3) pays success and failure with the same selection. [Boundary repetitions](progress.tex#L90) use the [ordinary implication](progress.tex#L226) with fixed entrance data. |
| 8.1, 8.2, 8.3 | Integrate the pointwise gain | [Coupling](progress.tex#L355), [calibration](progress.tex#L420), [signs](progress.tex#L567) and [marks](progress.tex#L679) use independent nominal draws at each fixed history. The finite sweep checks row constants. |
| 10.1, 10.2, 10.3 | Preserve reference mass across encodings | [Covering](transfer.tex#L1) counts multiplicities. [Clipping](histories.tex#L136) includes atoms. [Transport](histories.tex#L273) retains a Cartesian grid. [Caps](histories.tex#L78), [early expenses](histories.tex#L423) and [later expenses](histories.tex#L701) require persistent names and one pivot birth. |
| 10.4, 10.5, 10.6 | Pay for actual transcript and replay | [Blocks](histories.tex#L786) freeze old gaps. [Events](histories.tex#L1037) round auxiliary scores. [Rounds](histories.tex#L1303) enforce simultaneous tests under one comparator. This induction is outside the finite sweeps. |
| 6.1, 6.2 | Obtain price or correction | [Menu](adaptive_pricing.tex#L50) and [feedback](adaptive_pricing.tex#L147) require publication before the update, positivity, bounded precision and the product comparison. |
| 9.1, 9.2, 9.3 | Validate the signed search | [Exchange](pricing.tex#L2), [trajectory](pricing.tex#L87), [descent](pricing.tex#L186) and [alignment](pricing.tex#L290) require fixed bins and a fixed trajectory before fresh draws. Small tests cover examples only. |
| 9.4, 9.5, 9.6 | Accelerate without losing the joint guarantee | [Selection](pricing.tex#L558) controls switch tests. [Fill](pricing.tex#L680) returns to full rows. [Compact pricing](pricing.tex#L835) and the [winner oracle](pricing.tex#L1061) distinguish the terminal cases. |
| E.1, E.2, E.3 | Charge sequential access | [Appendix E](tapes.tex#L1) gives component bounds. The shorter archive changes virtual priors and requires the ancestor caps. Neither archive estimate covers arbitrary adaptive requests. |

## Prior results used

The reference is Hajiaghayi and Mittal, [Version 2](https://hexagonmath.org/2612.00833v2), at the source revision cited in the paper. The named results identify exactly which parts are imported.

* [Calibration for every compatible scaling](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/main.tex#L1520) gives the dyadic basis once the list inequalities hold. Section 12 supply the lists and the new service bound.
* [Leading data, Compressed logarithms and Moving an integer comparison](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/lp_search.tex#L283) supply symbolic minor bounds, sign preservation and endpoint transport. Appendix A changes the center computation.
* [Oriented lists and Coupled signs](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/progress.tex#L57) apply after checking label consistency. Section 7.8 repeats the boundary accounting with integrated errors.
* [Cartesian descriptors and grid posting](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/experts.tex#L67) are specialized to single-sign supported tuples and the indexed implementation.
* [Simultaneous selection](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/pricing.tex) is used for the winner oracle. The [two-winner proof](pricing.tex#L558) handles signed ranks.

## Checks and corrections

| ID | Location | Severity | Type | Issue | Resolution in the paper |
|---|---|---|---|---|---|
| F1 | 8.3, 12 | major | Range | Historical offsets can make a posting larger than 4R. | The ancestor recurrence bounds the integer length by a constant times the encoding length. |
| H1 | 10.13, 10.16 | major | Transport | Re-encoding additive tuples only would lose the product-gap mass estimate. | Keep independent integer axes for all guesses and transfer the supported points. |
| I1 | 10.14, second offset | major | Inequality | The low multiplier can exceed the left-endpoint value when the high mass is smaller than the band minimum. | Split independently with the same conditional mean and use Jensen before the binomial estimate. |
| J1 | 7.8, 10.17 | major | Voting | A label at an arbitrary nonmaximizing slot need not certify failure. | Vote using the scalar sign, with zero negative. A wrong vote forces strict failure. |
| L1 | 10.16 | major | Replay | Discounting a completed return can break the affine floor. | Put the discount inside the outer affine exit. Replay the active stack and widen after the last read. |
| M1 | 10.17 | major | Height | Exact recursive normalization can feed growing denominators into later weights. | Round only auxiliary scores. The row regret bound after rounding is at most 9/4 times the tolerance. |
| N1 | 10.18 | major | Joint guarantee | A moving comparator or a test only on selected rows would not prove the correction. | Use common feasible-bin representatives for signed rows, test the full law and bound each of the three filled inequalities separately. |

## Reconstructing the sequential argument

The [round 87 checker](../certificates/round87_pricing/ledger87.py) imports the numerical schedule and checks a separate RAM budget. Its output alone cannot identify the storage model of the earlier mathematical argument. The local derivation in `related_work/cascade/priced.md` explicitly refers to `related_work/paired/cost.md` and the delayed-disclosure proof in `related_work/paired/theory.md`. That derivation assumes the upstream LP reduction, labels, quantiles, pricing and transfer results. The numerical threshold is shared by two different implementation arguments.

The local source names below document provenance. The linked English proofs and verification code are included in this repository.

| ID | Location | Earlier issue | Current argument and scope |
|---|---|---|---|
| T1 | [E.5–E.6](tapes.tex#L387) | Simpler archives exceed three budgets. | Lemma E.5 adapts the paired restart argument. S5 uses the two original levels. For full bins at c7 and S7 the new parameters, frozen counter directory and working list replace the earlier compressed representation. Proposition E.6 is conditional on the event and reference bounds. |
| T2 | [E.4](tapes.tex#L262) | Pullbacks could duplicate requests. | A ground direction already includes the pivot and birth level. Nonground keys cancel the shift. Descriptor expansion follows the batched lookup. |
| T3 | [E.4](tapes.tex#L262) | A projector scan per coordinate costs degree six. | The method from `round73_sign/label.md` synchronizes independent tests of one matrix. The online lattice summary can be rescanned per request. |
| T4 | [E.4](tapes.tex#L262) | Insertion changes later requests. | Lemma E.4 restores the two recursive prefix constructions of `round65_sign/auction.md`. The alignment proof separately counts exact-length joins and ball scans. |

The older paired scheme uses the result of the contiguous packet service on later blocks. It changes the law used for pricing. Its guarantee does not speed up arbitrary online queries to a prescribed full archive. The new c7 and S7 estimates use the total field count even when disclosures are unevenly distributed across directions.

### End-to-end review of the fixed-tape proof

| ID | Location | Severity | Type | Issue | Argument supplied |
|---|---|---|---|---|---|
| T5 | 12, 14.8, E.6 | major | Setup | Repeated reads of per-seed data could exceed the online charge. | [Lemma 14.3](main_proof.tex#L248) evaluates each lift once and updates powered prefixes by digits. A full comparison scan uses only the scalar summaries. The floor ladder runs after its arguments are fetched. |
| T6 | 10, 14.8–14.9, E.5–E.6 | major | Composition | The visible partition changes the pricing trajectory. | [Lemma 14.2](main_proof.tex#L248) inducts on virtual reads. [Section 14.9](main_proof.tex#L434) applies mass domination at the outer exit and fixes demands on the resulting transcript before rank integration. |
| T7 | 9, 14.8 | major | Domain | The weighted alignment lemma requires positive weights but protection walls can have zero observation weight. | Keep these walls for radius and activity tests. Omit them in weighted alignment. With no positive observations the zero shift suffices. |
| T8 | 14.5, 14.9 | major | Rollback | A reverse write log alone supplies no tape head movement bound. | Preserve committed streams, map only the closed prefix and release uncommitted streams at rejection. New proxies survive rejection. |
| T9 | E.2, E.6 | major | Range | The cutoff at 12.264 can make the archive larger inside a stage than at its endpoint. | The new range test in [check_tapes.py](check_tapes.py) checks the upper envelope on both sides. The surviving side costs at most exponent 11.132 and occurs only through the thirteenth row. |

The fixed-tape proof uses the setup estimate in the [upstream LP search](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/lp_search.tex#L1486) for individual reductions, with the one-run center of Appendix A. [Tape simulation and sorting](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/app_sequential.tex) apply to the polylogarithmic stream count. [Packed access and simultaneous widening](https://github.com/TlatoaniHJ/linear-programming-bounds/blob/73884e7a15c983e6c65dac9df0dd232d86292212/paper/histories.tex#L100) apply only to the batches specified in Appendix E.

## Scope of verification

Run the thirteen commands in Section 15.1. The three early cases each contain 49 × 79 entries. The five later vectors contain 3 × 27 + 2 × 12 entries and cover seven rows through two smaller probe counts. The 591,558 gain cells exclude the comparison row of arity 25. The final seven rate tests use order 8000 directly. The growth margin at the stated exponent is exactly 776144037 / 2000000000000000000. The adjacent lower grid point has negative margin.

The local research sources for the adapted arguments include rounds 10, 12, 20, 21 and 73 on labels, rounds 53–56, 65–66 and 71–72 on expenses and moments, and the cascade, clockwork and soft-jump analyses on transfer and history. The public reproduction commands use only the files included here.

The proof review is internal. In particular, the adaptive lattice service, the continuous measure bounds in Section 10.14 and the nested execution in Sections 10.16–10.18 have no independent proof certificate. The finite checks do not run a general LP solver. The disclosure checks cover 512 small partitions, 1,280 counter services and 32,805 affine prefix inequalities. They establish no universal bound on a tape implementation. Universal success of the shorter schedules remains open.
