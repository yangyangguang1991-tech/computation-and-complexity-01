# CC-01-R089 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

With the prescribed first sender, for the labelled four-output instrument and unlabelled Cohen channel the proposed optimal half diamond error at k copies and m messages is 1-exp(-Θ(k γ<sup>m</sup>)). The respective bases are q and (Q ε)<sup>1/4</sup>.

## Hypotheses and limits

No preshared entanglement. Exact multiplication concerns labelled squared fidelity at fixed first speaker. The asymptotic diamond estimate is a different assertion.

## Reading the error scale

For 0 < γ < 1 put x = kγ<sup>m</sup>. On 0 ≤ x ≤ 1, concavity gives (1−exp(−c))x ≤ 1−exp(−cx) ≤ cx for any c > 0. On x ≥ 1 the same expression is bounded below by 1−exp(−c). This converts the exponential formula to order min(1,kγ<sup>m</sup>) with constants depending on the fixed instrument.

## Argument

For the unlabelled cycle Bob starts. Its residual Kraus operator is √(Qε)I and the failure factor per four messages is Qε. If Alice starts, an initial empty message shifts the same guarantee to 4ℓ+1 messages. Exact multiplication concerns labelled squared fidelity for a fixed first speaker.

## Checks and comparisons

Compose all four residual maps in their prescribed order. For parallel copies, check the converse after reducing the measurement task to its sampling problem.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Exact multiplication concerns the indicated labelled squared fidelity. The half-diamond approximation has two-sided exponential bounds.
