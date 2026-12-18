# CC-01-R036 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Positive stationary site kernels with a common lower bound admit a trajectory-based threshold under matching of full trajectories on unions of two supports. A shared refresh process separates update counts from physical time.

## Hypotheses and limits

The special central limit argument assumes independent targets, k/ln m tending to a strictly positive finite limit and a finite second moment. Positive clock variance requires nonconstant durations. Infinite support carries no input-bit polynomial guarantee.

## Closing a trajectory

For a positive stationary kernel with entries at least η, every stationary mass is at least η by stationarity. Replacing the initial stationary weight by a closing transition changes a path weight by a factor between η and 1/η. For a fixed number of independent sites this factor remains bounded independently of trajectory length.

## Argument

Count open trajectories for the window program. The closing transition in a cyclic count costs a factor controlled by η. In the refresh model the clock converts completed segments into elapsed rows. For a million independent targets the reported refresh quantiles at lengths one or three are 210,241,289.

## Dependence through a shared clock

Conditioning on the refresh history and assuming independence between local refreshes are different operations. A trajectory model must specify which random choices are shared, which are independent, and which are available to the scheduler.

## Checks and comparisons

Compare open and cyclic trajectory counts including the closing transition. For the shared clock, count completed segments and then convert that count to elapsed rows.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

A truncated likelihood is multiplied by two indicators. At quota one, multiplying by the hit count would erase the entire shortage event.
