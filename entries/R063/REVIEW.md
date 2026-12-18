# CC-01-R063 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Under ordinary tensor rank over F2, the even and odd formulas in the publisher abstract undercount the maximum for orders n≥15. At n=24 the proposed 354,294 summands can encode at most 13,817,466 bits.

## Hypotheses and limits

This statement is conditional on the domain and rank convention of the abstract. Full publisher text was unavailable. Counting proves existence without giving an explicit tensor, a precise maximum or a diagnosis of an error in a particular proof.

## Counting binary pure terms

Over the binary field each two-dimensional factor has three nonzero choices. No nontrivial rescaling identifies their products, hence there are 3<sup>n</sup> nonzero pure tensors. Including zero for padding gives at most (3<sup>n</sup>+1)<sup>r</sup> ordered sums of length r. If this is below 2<sup>2<sup>n</sup></sup>, some tensor has rank greater than r.

## Argument

There are 3<sup>n</sup> nonzero pure binary terms for format 2 by ... by 2. Allow zero for padding. At order 24 each choice fits in 39 bits, but all tensor entries require 2<sup>24</sup>=16,777,216 bits. A sharper sum of binomials treats the first orders.

## Checks and comparisons

The obstruction uses orders 15 and 16 and a parity-preserving growth step. The comparison is conditional on the tensor-rank interpretation of the published abstract. The full publisher text was not checked.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The entire floor of half the dimension is in the exponent. The counterexample concerns the stated ordinary binary tensor rank convention.
