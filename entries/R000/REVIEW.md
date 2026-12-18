# CC-01-R000 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Conjecture 11 fails at eight vertices under its unrestricted reading. Under the special orders of Proposition 10 the stated equality holds.

## Hypotheses and limits

The forbidden path uses three distinct vertices. The distinguishing counts at orders 1 through 4 are 0, 2, 3, 4. At order 8 the answer is 5 while c(4)+1 = 4. At order C(2l+1,l)+1 for l at least 2 the ordinary index at half order is 2l, so both sides are 2l+1.

## Chain intersections

If a chain hits h labels and every two hits require a different reciprocal match at each endpoint, each hit has at least h−1 reciprocal colors. For h > 0 the total charged to the chain is therefore at most h/h = 1. A fixed j-set in a uniform chain on m coordinates has probability j!(m−j)!/m! = 1/C(m,j). This calculation requires the reciprocal-match condition on the labels.

## Argument

Write B(j) for the middle binomial coefficient. Weight a vertex hit by a random maximal chain by 1/(r+1) when it has r reciprocal colors. Simultaneous hits require distinct reciprocal matches. Taking expectations bounds the capacity by max (r+1)B(k-r) = 2B(k-1) for k at least 3. Paired middle labels attain it.

## The special orders

The unrestricted formulation and the sequence in Proposition 10 have different quantifiers. The eight-vertex obstruction addresses the former. For a finite check of the upper bound at eight vertices, test all 8! vertex permutations on the displayed five-color matrix. At four vertices, enumeration must retain labeled colorings until the action on the vertices has been tested. The maximal-chain inequality supplies the all-order lower bound.

## Checks and comparisons

The unrestricted interpretation and the special sequence must remain side by side. No author correspondence or official erratum is claimed.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The interval obstruction requires odd s. The counterexample t = 4 uses no parity assumption on t. A directed path has one local anticommutation.
