# Proof status for the quartic schedule

The numerical threshold belongs to Proposition 2. Corollary 3 applies it to general LP under the assumptions in Section 5. The following checks distinguish statements about a fixed record or table from statements about the execution producing it.

| Question | Established in this draft | Remaining implication |
|---|---|---|
| Which reference is protected by adaptive pricing? | Sections 9 and 9.4 give a product-law comparison, conditional rank selection and a single menu row across all witness rounds of a fixed-bin attempt. | Prove that the implemented correlated learner meets the weighted-mean tolerance and that the true penalized witness has the required current mean. Tie the monotone failure profile and external integral credit to its calibrated outputs on every stage. |
| Can the score be carried through history changes? | Section 10 proves a six-draw positive-part bound, a recursive comparison under positive transport, and the integrated widening budget. | Construct the common atom space including new pivots and prove domination after all contributions to the same atom are added. Verify that the resulting transported masses are bounded by the supplied profile tables and that a single reference survives changes of encoding. |
| Does the final service fit exponent five? | Section 11 proves the indexed quantile bound and the fixed-bin aggregation needed to defer registration. | Give the full sparse auxiliary price algorithm on arbitrary correlated tables with total work within the service budget. Prove the bounds on newly generated records and on rational heights after retries and re-encoding. |

## Boundary cases used in the audit

* On zero child failure the selection assigns no mass. The pointwise external credit then equals the cell cap. A positive child target cannot be used there.
* A distribution selected after all witness rounds is valid only if the same distribution works for the entire attempt. Per-round regret with a moving comparator does not follow from the row-wise calculation.
* With two descriptors contributing unit mass to the same atom, separate unit bounds allow total mass two. A unit cap on that atom must be proved after aggregation.
* If exact registration were required at each of a linear number of tentative prices, the naive terminal bill would be a sixth power. The fixed-bin argument applies to the ascent only.

## Verification scope

Run the three commands in Section 12.1 from the repository root. The tests reuse fixed profile and marked-mass data. They do not generate a transcript of a general LP execution. The additional arity-25 row is a comparison case outside the twenty-stage schedule.
