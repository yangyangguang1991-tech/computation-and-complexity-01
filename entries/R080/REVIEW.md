# CC-01-R080 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Put H = ln(1/η) and n = max(1,H/ln(e+H/L)), where η is the error and L is the brightness cap. With d fixed modes, a list serving every energy budget at a sufficiently large fixed error multiplier requires order n<sup>2d</sup> settings. Fixing positive E and a positive brightness cap in advance gives order n<sup>d</sup> ln n.

## Hypotheses and limits

Quantifier order is essential. The universal list is selected before E is known. The setting count does not include repeated calls needed to estimate outputs.

## Counting grid settings

In d complex modes, coordinates have 2d real components. A Cartesian grid with h choices for each real component has h<sup>2d</sup> settings. Repeated calls at an existing grid point leave this count unchanged. The grid count by itself gives no lower bound for scattered or energy-dependent lists.

## Argument

A grid gives a universal list. For the converse, too few evaluation constraints leave an undetected direction. The fixed-energy argument exploits a different approximation region. Near-vacuum and scattered single-mode lists have separate estimates.

## Checks and comparisons

Keep the list size separate from the number of samples per setting. Compute the truncation level using the same brightness and error conventions in both bounds.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The universal and fixed-energy settings bounds use sufficiently large constant multipliers. The count excludes repeated samples at a setting.
