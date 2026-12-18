# CC-01-R055 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Intersection strictly greater than 128 with the fixed elliptic code forces equality under the stated extremal parameters. One structural branch of the classification is excluded.

## Hypotheses and limits

Exactly 128 is insufficient. The residual h=0 branch remains. Matching counts alone cannot settle existence of that branch.

## The half-intersection example

Suppose the four symbols occur equally often in a chosen column of the 256-row code. Transposing two symbols in that column fixes 128 rows and moves the other 128 by distance one. Minimum distance greater than one prevents any moved row from belonging to the original code. The intersection is exactly 128, explaining the strict threshold.

## Argument

Swapping two symbols in a column changes exactly 128 rows. None can be another original word since the old minimum distance is twelve. A candidate residual 3-(17,5,3) design would have 204 blocks. The slice verifier enumerates maps and checks the surviving forms.

## Checks and comparisons

Do not rely on withdrawn versions of arXiv:2504.09372 or arXiv:1205.1431 for uniqueness. The surviving branch and the 8 by 6,128 matching subproblem require their own assessment.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Six pairing tables lead to eight block matrices. All 6,128 matches per matrix fail a neighborhood test. The zero-multiplicity branch is separate.
