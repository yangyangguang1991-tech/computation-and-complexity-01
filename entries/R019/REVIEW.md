# CC-01-R019 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For tensor powers of the encoded plus state at absolute expectation threshold t, the supremum over copy counts is the maximum of (36/7)<sup>h</sup> 9<sup>l</sup> over nonnegative integers with (√(2)/3)<sup>h</sup> (1/3)<sup>l</sup> ≥ t. The exponent is log(36/7)/log(3/√(2)).

## Hypotheses and limits

The encoded Hoggar cases and the stated entangled stabilizer inputs share an exponent. This does not identify every threshold curve or handle arbitrary entangled logical inputs across blocks.

## Eliminating five low factors

Replacing (h,l) by (h+7,l−5) multiplies the absolute expectation by 2<sup>7/2</sup>/9, greater than one because 128 > 81. It also multiplies the objective by (36/7)<sup>7</sup>/9<sup>5</sup>, greater than one since 36<sup>7</sup> > 7<sup>7</sup>·9<sup>5</sup>. Every feasible pair with l ≥ 5 is strictly dominated. At a positive threshold only finitely many pairs remain.

## Argument

The 256 Pauli labels split into identity, 36 high, 63 low and 156 zero. There are 72 maximum commuting high sets of size seven. Their spans cover each high label fourteen times and each low label eight times, giving a local sampling kernel.

## Incidence totals

The 72 commuting spans contribute 36·14=504 high-label incidences and 63·8=504 low-label incidences. The identity contributes 72 and the remaining labels contribute 36·2=72. The total 1,152 equals 72·16. Incidences per fixed label give the probabilities 7/36 and 1/9. These marginals provide a covering distribution, whereas the converse uses the distinct prefix construction.

## Checks and comparisons

Verify that each high label is covered with probability 14/72 and each low label with probability 8/72. Check the tensor-product upper bound against the prefix construction for the lower bound.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The exact curve uses the encoded plus input. At threshold 2/5 the encoded zero input gives a commuting family and fractional chromatic number one.
