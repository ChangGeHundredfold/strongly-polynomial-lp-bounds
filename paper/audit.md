# Proof status for the quartic schedule

The numerical threshold belongs to Proposition 2. Corollary 3 applies it to general LP under the assumptions in Section 5. The following checks distinguish statements about a fixed record or table from statements about the execution producing it.

| Question | Established in this draft | Remaining implication |
|---|---|---|
| Which reference is protected by adaptive pricing? | Sections 9.5-9.15 give the two feedback exits, a fixed comparator, acceleration and the seven-position anchor representation. | Verify that the LP histories supply the assumed tables and publication conditions. Derive the calibrated pointwise sign bounds underlying the integral credit. |
| Can the score be carried through history changes? | Section 10.7 derives relative and absolute caps with persistent names, a single pivot birth and additive projection of collisions. | Check the splitting and multiplier assumptions for the supplied marked tables. Verify that the reference survives re-encoding with the stated loss. |
| Does pricing fit the service exponents? | Sections 9.14-9.15 bound the signed search at arities 7 through 24. Section 11.5 handles the final winner tables. | Include the work to produce and retain the original rows and bound record counts and heights after retries and changes of encoding. |

## Accelerated signed pricing audit

The results below apply in the indexed exact-scalar model. All tolerances other than the fixed row constants can be chosen with inverse polylogarithmic precision for the table selection and the outer fee estimates. The inner search uses finer grids.

| ID | Location | Severity | Type | Issue | Needed closure |
|---|---|---|---|---|---|
| A1 | Sections 9.10-9.12 | major | Time | Separate per-box costs lose a power. | Resolved for the fixed search law by the translated potential and the deletion bound. |
| A2 | Sections 9.13-9.14 | major | Adaptivity | One-winner accuracy does not control the score of a switch. | Resolved by a uniform two-winner estimate grouped by center names, followed by a one-sided fill. |
| A3 | Section 9.15 | major | Representation | The compressed menu can leave the original bins. | Resolved for one event using good comparisons, inward rounding and an explicit allowance for bad keys. Verify the grid and accuracy on reconstructed inputs. |
| A4 | Sections 9.9 and 12 | blocker | Application | The integral requires calibrated sign estimates on every actual row. | Derive these estimates including marks, the success term and the posting denominator. |
| A5 | Sections 10-12 | blocker | History | Event-level storage does not bound the cost or reference loss of all history changes. | Prove the aggregate transport, height and regeneration bounds across stages. |

## Boundary cases used in the audit

* On zero child failure the selection assigns no mass. The pointwise external credit then equals the cell cap. A positive child target cannot be used there.
* A distribution selected after all witness rounds is valid only if the same distribution works for the entire attempt. Per-round regret with a moving comparator does not follow from the row-wise calculation.
* With two descriptors contributing unit mass to the same atom, separate unit bounds allow total mass two. A unit cap on that atom must be proved after aggregation.
* If exact registration were required at each of a linear number of tentative prices, the naive terminal bill would be a sixth power. The fixed-bin argument applies to the ascent only.

## Verification scope

Run the six commands in Section 12.1 from the repository root. The tests reuse fixed profile and marked-mass data. They do not generate a transcript of a general LP execution. The additional arity-25 row is a comparison case outside the twenty-stage schedule.

**Residual risk remains open for general LP.** The pricing theorem assumes its input interface.
