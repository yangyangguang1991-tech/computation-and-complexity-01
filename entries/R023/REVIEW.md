# CC-01-R023 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Family A requests X and Z on each site and XX, XZ and ZX on each pair. Family S adds all ZZ requests. For at least three sites this costs exactly one additional setting in the hardware model.

## Hypotheses and limits

The exchange preserves site count, row count and feasibility on the hardware. It can change individual rows. The unrestricted common-eigenbasis version uses the middle binomial coefficients of k and k-1.

## Restriction of a schedule

Deleting the ZZ requests turns every feasible schedule for the larger family into one for the smaller family. In the other direction a single row measuring Z on every site covers all missing pairs simultaneously. The two optimal row counts therefore differ by zero or one. Proving a positive difference requires the capacity bound as well.

## Argument

The pairing operations can be concentrated in a prescribed row. For k=2r+2 rows the capacity is C(k,r+2) plus the maximum of b-σ<sub>r</sub>(b) from zero to min(mu,C(k-1,r)), where mu is maximum matching size and σ is the lower shadow of the colex segment.

## Encoding a physical row

A letter specifies a local axis. An integer is a zero-based partner index, so a pair joining sites 0 and 3 has entries 3 and 0. In the sixteen-site example the two rows containing paired measurements can be replaced by one prescribed paired row without changing the six-row budget. The demand count is 2·16+3·120=392. The transformation preserves feasibility and need not minimize the number of hardware edges.

## Checks and comparisons

Compare the capacity at zero matching budget with the product measurement value. At each jump, verify the existence of a matching of the required size in the hardware graph.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The labels must intersect in pairs. A strict inclusion gives one extra X label at the larger set. The extra-row conclusion starts at three sites and the even capacity formula at four rows.
