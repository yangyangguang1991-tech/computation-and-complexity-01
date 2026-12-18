# CC-01-R088 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix the first speaker and independent input pairs. Require the exact product output law on every input, conditional independence of the public transcript and the inputs given the output vector, and almost sure termination. A coordinate finishes when the public transcript first determines its output. The maximum probability of meeting every deadline and the minimum probability of missing every deadline each factor into the corresponding one-task optima.

## Hypotheses and limits

A message may jointly address many tasks. Cost counts messages regardless of their bit lengths. Rigidity of an average-optimal protocol need not hold for arbitrary protocols.

## Two independent schedules

If the respective one-task success probabilities are 1/4 and 5/8, independent use gives both successes with probability 5/32 and both failures with probability 9/32. The latter is the product of the complementary probabilities. Complementing 5/32 instead counts every outcome containing at least one failure. With correlated posteriors, minimization over vertices and averaging need not commute. In the rational example the average of the separate minima is 701/10080, strictly below the minimum after averaging, 2731/18000. The finite rectangular calculation involves 84 rectangles and 86,016 vertex comparisons. Its initialization requires the joint posterior.

## Argument

At a=1/3 and deadlines two and three the one-task success values are 1/4 and 5/8. Joint all-success is 5/32, all-timeout is 9/32 and at least one success is 23/32. The two extrema require separate inequalities.

## Checks and comparisons

Multiply the two success probabilities and then the two failure probabilities. Complement the second product and check which extremum each inequality controls.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The product laws have a common first speaker. The events of all successes and all failures are not complementary.
