# Proof status for the quartic schedule

The numerical threshold belongs to Proposition 2. Corollary 3 applies it to general LP under the assumptions in Section 5. The following checks distinguish statements about a fixed record or table from statements about the execution producing it.

| Question | Established in this draft | Remaining implication |
|---|---|---|
| Which reference is protected by adaptive pricing? | Sections 9.5-9.19 give the feedback alternatives, the accelerated search, and the calibrated integral for the nominal local law of each stage. | Prove that LP label queries and reconstructed histories supply the consistent demands, independent nominal draws and grid conditions on every probe. |
| Can the score be carried through history changes? | Section 10.7 derives relative and absolute caps with persistent names, a single pivot birth and additive projection of collisions. | Check the splitting and multiplier assumptions for the supplied marked tables. Verify that the reference survives re-encoding with the stated loss. |
| Does pricing fit the service exponents? | Sections 9.14-9.15 bound the signed search at arities 7 through 24. Section 9.16 gives the faster alignment needed by S7, and Section 11.5 handles the S5 winner table. | Include the work to produce and retain the original rows and bound record counts and heights after retries and changes of encoding. |

## Accelerated signed pricing audit

The results below apply in the indexed exact-scalar model. All tolerances other than the fixed row constants can be chosen with inverse polylogarithmic precision for the table selection and the outer fee estimates. The inner search uses finer grids.

| ID | Location | Severity | Type | Issue | Needed closure |
|---|---|---|---|---|---|
| A1 | Sections 9.10-9.12 | major | Time | Separate per-box costs lose a power. | Resolved for the fixed search law by the translated potential and the deletion bound. |
| A2 | Sections 9.13-9.14 | major | Adaptivity | One-winner accuracy does not control the score of a switch. | Resolved by a uniform two-winner estimate grouped by center names, followed by a one-sided fill. |
| A3 | Section 9.15 | major | Representation | The compressed menu can leave the original bins. | Resolved for one event using good comparisons, inward rounding and an explicit allowance for bad keys. Verify the grid and accuracy on reconstructed inputs. |
| A4 | Sections 9.17-9.19 | major | Local progress | A per-tuple fee improvement fails on the all-inactive tuple. | Theorem 9.11 proves the integral after completing inactive signs and averaging the joint mark law. |
| A6 | Section 9.16 | major | S7 | The six-position auxiliary score includes a negative rank weight. A single-winner estimate is insufficient. | The signed proof applies using the faster alignment test, with the five-to-six comparison checked directly. |
| A5 | Sections 10-12 | blocker | History | Event-level storage does not bound the cost or reference loss of all history changes. | Prove the aggregate transport, height and regeneration bounds across stages. |

## Calibrated integral audit

The pointwise claim fixes the coupled signs and averages over the independently drawn local reference. The marks may depend on the slots. The result gives no lower bound for each ordered tuple separately.

| Scheduled rows | True draws | Input to the progress check | Cells |
|---|---:|---|---:|
| 24 through 12 | 6 | p0 with the selected fee and mark cap | 486,798 |
| t10_11, t10, c9, c7_8, c7 | 6 | s104, r090 and r070 with the applicable fee | 87,480 |
| S7 | 5 | Signed six-position auxiliary score | 3,456 |
| S5 | 4 | Scaled five-position winner | 13,824 |

The [typeset fees and credits](calibrated_rows.tex) are checked against the row data. The 591,558 scheduled cells exclude the comparison row of arity 25. The scaled failure margins exceed 0.0001. The success test also checks the available rank capacity where negative intercepts are possible. The posting denominator is charged once in the expense, separately from the numerator estimates.

## Boundary cases used in the audit

* On zero child failure the selection assigns no mass. The pointwise external credit then equals the cell cap. A positive child target cannot be used there.
* A distribution selected after all witness rounds is valid only if the same distribution works for the entire attempt. Per-round regret with a moving comparator does not follow from the row-wise calculation.
* With two descriptors contributing unit mass to the same atom, separate unit bounds allow total mass two. A unit cap on that atom must be proved after aggregation.
* If exact registration were required at each of a linear number of tentative prices, the naive terminal bill would be a sixth power. The fixed-bin argument applies to the ascent only.

## Verification scope

Run the eight commands in Section 12.1 from the repository root. The sign checks reconstruct all six gain profiles from their row weights, knot data and, where needed, conditional squares. The cell tests take the history expenses and marked-mass data as inputs. They do not generate a transcript of a general LP execution. The additional arity-25 row is a comparison case outside the twenty-stage schedule.

**Residual risk remains open for general LP.** The pricing theorem assumes its input interface.
