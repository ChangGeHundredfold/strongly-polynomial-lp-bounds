# Proof status for the quartic schedule

The numerical threshold belongs to Proposition 2. Corollary 3 applies it to general LP under the assumptions in Section 5. The following checks distinguish statements about a fixed record or table from statements about the execution producing it.

| Question | Established in this draft | Remaining implication |
|---|---|---|
| Which reference is protected by adaptive pricing? | Sections 9.5–9.9 prove the current-mean and correction estimates with a fixed comparator, the signed exchange inequality, termination of the full-table version and the coupled rank integral. | Derive the pointwise calibrated sign bounds for the actual rows. Verify the publication and grid conditions across the schedule. Bound the accelerated search and its approximation errors. |
| Can the score be carried through history changes? | Section 10.7 derives relative and absolute caps with persistent names, a single pivot birth and additive projection of collisions. | Check the splitting and multiplier assumptions for the supplied marked tables. Verify that the reference survives re-encoding with the stated loss. |
| Does the final service fit exponent five? | Section 11 derives the indexed quantile and registration bounds and a correlated single-winner oracle for arities five and six. | Account for the full service including signed ranks at earlier stages, table construction, regenerated records, retries and rational heights. |

## Boundary cases used in the audit

* On zero child failure the selection assigns no mass. The pointwise external credit then equals the cell cap. A positive child target cannot be used there.
* A distribution selected after all witness rounds is valid only if the same distribution works for the entire attempt. Per-round regret with a moving comparator does not follow from the row-wise calculation.
* With two descriptors contributing unit mass to the same atom, separate unit bounds allow total mass two. A unit cap on that atom must be proved after aggregation.
* If exact registration were required at each of a linear number of tentative prices, the naive terminal bill would be a sixth power. The fixed-bin argument applies to the ascent only.

## Verification scope

Run the five commands in Section 12.1 from the repository root. The tests reuse fixed profile and marked-mass data. They do not generate a transcript of a general LP execution. The additional arity-25 row is a comparison case outside the twenty-stage schedule.
