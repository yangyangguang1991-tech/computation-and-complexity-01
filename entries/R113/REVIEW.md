# CC-01-R113 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix s,J. Assume constructible seeds at every large m with no short kernel, range Θ(m<sup>s</sup>) and O(m<sup>s-1</sup>) missed points. The proposed completion keeps the order and supplies J disjoint weight-s representations of each nonzero target.

## Hypotheses and limits

This is a conditional construction. The seed existence and effective construction assumptions do not follow for arbitrary s from the completion step.

## Residual expectation

If a block has at most C m<sup>s−1</sup> missed targets out of at least c m<sup>s</sup> equally likely targets, its miss probability is at most C/(cm). For independent choices in s+1 blocks the probability that all miss is O(m<sup>−s−1</sup>). Multiplying by O(m<sup>s</sup>) targets gives expected residual O(1/m). Independence across targets is unnecessary.

## Argument

Each batch uses s+1 blocks. With failure O(1/n) per block, the expected residual count is O(n<sup>s</sup>/n<sup>s+1</sup>). Separate batches provide disjoint supports. Commuting completion also uses the retained checks' tail-rank hypothesis.

## Checks and comparisons

After removal of at most s columns the old X part must still have full row rank in the prescribed tail. The batches must have disjoint supports.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Conditional failure is bounded after revealing all previous blocks. Disjoint batches provide disjoint supports. The construction assumes available seeds at every large length.
