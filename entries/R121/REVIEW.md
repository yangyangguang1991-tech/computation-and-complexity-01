# CC-01-R121 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For every fixed prime power q and all integer lengths n tending to infinity the proposed independent domination number is asymptotic to q<sup>n</sup>/(1+(q-1)n).

## Hypotheses and limits

The alphabet size is fixed. The ordinary covering may have adjacent centers. Independent domination forbids them. The assertion is asymptotic and does not give exact finite-length optima.

## The universal lower bound

A closed radius-one ball in the q-ary Hamming graph contains 1+n(q−1) vertices. The union of the balls centered at a dominating set contains all q<sup>n</sup> vertices. The cardinality is consequently at least q<sup>n</sup>/[1+n(q−1)]. A matching all-length upper bound must control its input covering family for every sufficiently large integer length.

## Argument

The finite conversion accepts a radius-one covering with adjacent centers. In the q=4, n=21 quotient test, 2,560 of 65,536 states are centers, with density 5/128. Cohen et al., Section 3, Proposition 3.3 on page 194 supplies the ordinary covering limit. The English paper also derives the input separately.

## Checks and comparisons

Cohen et al., Covering Radius 1985–1994, Section 3, p. 192, distinguish the lower limit from the ordinary limit of the minimum covering density. Proposition 3.3 on p. 194 gives the ordinary radius-one limit for fixed prime powers. This covers all growing lengths. The conversion to independent centers requires its own proof.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite lift uses ordinary covering with adjacent centers allowed. The all-length interpolation assumes a fixed prime-power alphabet.
