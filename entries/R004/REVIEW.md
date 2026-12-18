# CC-01-R004 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

We reproduce Fairfax-Ball’s result for the five-vertex path. Uniform output is in the closure, and no finite strictly positive rate vector attains it. The classification through order four is also prior work.

## Hypotheses and limits

The positive-rate family and the exact variation distance appear in Fairfax-Ball’s proof. An induced five-vertex path alone need not obstruct uniformity on a larger graph.

## An endpoint event

The event that both endpoint clocks beat their respective neighbors has probability ae/[(a+b)(d+e)]. It forces the output containing both endpoints. Conversely each selected endpoint must beat its neighbor or have that neighbor blocked. The upper bound for the output {2,4} needs only necessity. An earlier endpoint would enter immediately, so the probability is at most bd/[(a+b)(d+e)]. Under a > b and e > d both factors are strictly below 1/2.

## Argument

For rates (a,b,c,d,e), uniformity forces a>b and e>d. The output {2,4} requires two independent races and has probability at most bd/((a+b)(d+e)) < 1/4. With (1,1,t,1,1) the variation distance is t(3t+10)/(4(t+2)(t+4)). At t=1/10 it is 103/3444.

## Positive rates and a limiting law

A sequence of positive rate vectors can approach the uniform output law even when no positive vector attains it. The five-vertex family and the exact total variation expression are a reproduction of Fairfax-Ball’s calculation. Nonexistence at finite rates requires an argument over the entire positive orthant.

## Checks and comparisons

Derive the two endpoint inequalities under exact uniformity. Evaluate the variation distance along the positive-rate family before taking its limit at zero.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The path construction and total variation expression reproduce Fairfax-Ball. The limiting distribution lies in the closure of the positive-rate family.
