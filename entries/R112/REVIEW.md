# CC-01-R112 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For each fixed s in {5,6,7}, the minimum size among maximal codes, with purity in the quantum model, is Θ(2<sup>n</sup>/n<sup>s</sup>) for every sufficiently large n. The constructions have distance s+1 and syndrome radius s.

## Hypotheses and limits

The experiment tests only the seed. The construction also requires a completion step, a derandomization argument and, for the stabilizer variant, simultaneous commutation. No practical length threshold, sharp constant or extension to s≥8 is certified.

## The covering lower bound

A radius-s binary Hamming ball has ∑<sub>j=0</sub><sup>s</sup> C(n,j) elements. If maximality forces these balls around the code to cover the entire space, their sizes sum to at least 2<sup>n</sup>. For fixed s this gives a lower bound of order 2<sup>n</sup>/n<sup>s</sup>. The construction of codes attaining that order also needs the separation condition.

## Argument

With all auxiliary tags zero, odd class parities require one column from each class of a single block. Even parities give up to two within-class pairs, including the empty sum. The two sets of targets have sizes 31,805 and 32,462. Their union misses only 14173, 23535 and 32507.

## Checks and comparisons

The 245-column example has 963 targets without a transversal. Within-class pairs recover 960 of these. Only three of the 32,768 principal targets with zero auxiliary tags remain uncovered at weight at most five. The six-column check covers 73,451,720 triples. The seven-column count of 116,704,364 includes mixed cases handled by projection.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The X block of B has full row rank, excluding a nonidentity pure X stabilizer. The finite test checks the zero-tag slice independently of the general completion argument.
