# CC-01-R037 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The offline adjacent-integer concentration claim assumes k≤C ln m, where m is the number of leaves. The online optimal distribution is a convolution of hitting times without this restriction.

## Hypotheses and limits

Foresight concerns the settings table alone. For k much larger than ln m, only the common first term q<sup>2</sup> k is claimed here. The offline 95 percent figure is at most 93. Its large second-moment certificate has not been independently replayed.

## Stacks indexed by the center

Preassign an independent infinite stack of leaf rows to each center letter. At each decision expose only the next unused row of the chosen stack. Conditional on the revealed history this row has its original law. The number of uses required for each letter is a function of that stack alone. A policy that never uses a completed stack spends exactly the sum of these independent requirements.

## Argument

Preassign an independent leaf-row stack to each center letter. Every online policy needs the sum of stack completion times. Finishing one stack at a time achieves it. At fixed k the saving from knowing the table is q ln ln m / (-ln(1-1/q)) up to a tight remainder.

## Information available at a decision

The online controller chooses without the future trajectory. The offline optimum may depend on the full trajectory. Access only to the current row lies between these conventions. A bound proved in the offline model therefore needs a separate implementation argument before it can be used for an online policy.

## Checks and comparisons

For three axes, a million leaves and unit quota, the online convolution gives quantiles 108, 116 and 126. The offline upper certificate is a different calculation.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

For a million leaves the first two stated quantiles equal 86. For the upper quantile the result is an upper bound of 93.
