# CC-01-R087 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For independent uniform inputs and symmetric bias a, one geometric protocol optimizes every completion deadline under almost sure completion. Its expected message count is 2+1/(2a).

## Hypotheses and limits

Each optimization has its own feasible set. An abandoned branch supplies no exact sample. Asymmetric inputs and the information cost of a deadline require separate formulas.

## The tail-sum identity

For an almost surely finite nonnegative integer message count M, write M as the sum over j ≥ 0 of the indicators of M > j. Monotone convergence gives E M = ∑ P(M > j). A single protocol minimizing every deadline tail therefore minimizes the expected count as well. Separate optimizers at different deadlines would not yield this conclusion.

## Argument

Stopping is public and one message counts as one round. At a=1/3 and m=2 the least timeout probability under eventual completion is 3/4. Allowing abandonment instead gives minimum abort probability 1/4.

## Checks and comparisons

For two messages at a=1/3, follow all public stopping branches. Separate timeout with eventual completion from abandonment of the task.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The first treatment includes unequal biases. The second isolates the symmetric law. Allowing abandonment changes the two-message quantity from 3/4 to 1/4.
