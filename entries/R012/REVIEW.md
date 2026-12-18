# CC-01-R012 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Using base-two logarithms divided by C(n,2), perfect and h-perfect labelled graphs both have exponent 1/2. This addresses one strict step of equation (16) in Xu et al., version 1.

## Hypotheses and limits

Identical exponents imply neither identical classes nor a counting ratio tending to one. Classical h-perfection and the quantum property are different. The six-vertex certificate includes the partitions.

## The bipartite lower bound

Fix the two labelled parts with sizes floor(n/2) and ceil(n/2). Every choice of cross edges gives a different bipartite graph. The logarithm to base two of this count is floor(n²/4). Division by C(n,2) gives the limiting lower bound 1/2 without any correction for multiple partitions.

## Argument

Add a true twin of vertex 0 to a five-cycle. The vector (2,4,3,3,4,2)/8 satisfies clique and induced odd-cycle inequalities while its sum is 9/4 and the independence number is 2. The four partition types exclude all H(3,s) classes in the hereditary speed theorem.

## What the graph counts decide

The six-vertex graph obtained by adjoining a true twin to the five-cycle has independence number two. The vector (2,4,3,3,4,2)/8 has weight 9/4. The finite check covers the sixteen nonempty cliques, four odd simple cycles and the indicated partitions. The asymptotic count uses the hereditary-class theorem in addition to these checks. Equality of the first two normalized exponents refutes the strict chain in Eq. (16) without determining the final quantum exponent.

## Checks and comparisons

Sum the six coordinates of the witness and bound the size of an independent set. Verify each partition separately before applying the hereditary speed theorem.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The six-vertex witness challenges the strict comparison in equation (16) of the cited version. The exponent alone leaves the counting ratio undecided.
