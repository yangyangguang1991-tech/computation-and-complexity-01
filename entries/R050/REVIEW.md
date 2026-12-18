# CC-01-R050 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For odd M = 2k + 1 ≥ 7 and lengths divisible by the binomial coefficient C(M,k), no binary code is optimal at every erasure probability. A star construction improves on the fair weak flip code at high erasure probabilities.

## Hypotheses and limits

The two-coordinate deficit controls the leading difference near total erasure. The minimum-distance condition at low erasure rates supplies the second part of the proof. No classification at every intermediate erasure probability is asserted.

## Balancing the fair array

Using every column of weight k on 2k+1 messages gives length C(2k+1,k). A specified pair of messages differs in exactly 2C(2k−1,k−1) columns, by choosing which message receives a one and filling the remaining positions. For seven messages this gives length 35 and pair distance 20. Equality of distances alone need not control erasure decoding.

## Argument

For M=7 and length 35 take all weight-three columns, or take two copies of each of the fifteen weight-three columns containing the first bit and add masks 7,13,25,49,35. The two-retained-column deficits are 70 and 50. Replication extends the comparison.

## Checks and comparisons

Two exact methods, inclusion–exclusion and a recurrence on partitions of the messages, agree on the error difference at erasure probability 29/30. The test also exhausts all nonconstant five-message column multisets through length six, up to independent column complements.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

High and low erasure regimes exclude a common optimum for the specified odd family. The length-35 deficits are 70 and 50.
