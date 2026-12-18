# CC-01-R093 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed exact budget T and a nonconstant symmetric promise on exactly 2T+1 weights, only finitely many cases beyond generalized Deutsch-Jozsa and complements are proposed. At T≥2 the list size is at most T<sup>O(T)</sup>.

## Hypotheses and limits

The bound counts exceptions. Running time and complete regeneration of the general list are separate matters. This example is a partial function.

## Uniqueness on the promised weights

A real polynomial of degree at most 2T is uniquely determined by its values on 2T+1 distinct weights. The difference of two interpolants would have more roots than its degree. This proves uniqueness of the candidate polynomial, leaving realizability by a query algorithm as an independent requirement. Twelve symbolic certificates at fixed small degrees apply on their entire parameter intervals. The finite exclusions involve 18,697 candidate configurations of interior zeros. Rational interval checks of the displacement of derivative roots for 28 parameter choices serve a different purpose from the exclusion. Checks of the query matrices and all weight probabilities in eight cases are finite tests.

## Argument

Generate candidate lengths and accepted weights from the root constraints, identify complements by a fixed label convention and test quantum realizability. For T=2 on six bits, accepting weights 1,5 and rejecting 0,3,6 leaves 2,4 outside the promise.

## Checks and comparisons

Check candidate root sets before identifying complementary labels. For each remaining set, distinguish the polynomial constraints from the conditions for quantum realizability.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The polynomial argument bounds the number of candidates. A separate Gram feasibility test is needed to decide realizability.
