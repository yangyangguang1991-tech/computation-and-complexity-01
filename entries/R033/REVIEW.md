# CC-01-R033 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

With fixed alphabet, locality and a uniform probability floor η, combine duplicate support-word requests at their largest quota. An explicit support list determines a first-order completion threshold.

## Hypotheses and limits

Complexity depends on the explicit lists and the trial horizon, so binary quota encoding matters. For two disjoint binary requests after one row the LP can give 1 while failure is 15/16. First-order relative accuracy cannot certify a finite confidence level.

## Combining repeated requests

Repeated requests for the same word on the same support use the identical count in every realization. Their conjunction is exactly the inequality that this count reach the maximum of the quotas. This reduction preserves the entire completion-time distribution, even with biased letters.

## Argument

The general biased, repeated-quota method uses a linear program over local counts. Two-site counts i,j and intersection t reduce to four cells and a capacitated flow. Peeling covers biased one-hit requests or uniform two-site repeated quotas with q≥3 in their respective regimes.

## What the asymptotic threshold measures

Changing the overlap of interaction supports already changes the leading completion constant with a fixed sampling law. For an explicit graph, coincident support-word requests should first be merged by taking their maximum quota. Neither of the two extremal constants alone yields an exact finite-confidence guarantee for such a list.

## Checks and comparisons

For fixed marginal hit counts, list all feasible simultaneous hit counts below the quota. Sum their multinomial masses to obtain the arc capacity. Compare the resulting flow bound with exact failure probabilities on two requests.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite linear program bounds failure. Two disjoint binary requests can have failure probability 15/16 even when its value is one.
