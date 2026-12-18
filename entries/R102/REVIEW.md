# CC-01-R102 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

At p=2<sup>t</sup>-1 with t≥4, every integer from one through 2<sup>p</sup>/(p+1) is proposed as a complex dimension of a maximal code correcting one X error. This gives 1 through 2,048 for p=15.

## Hypotheses and limits

Away from Hamming lengths only bounds are given. The endpoint check is separate from verifying every interior construction.

## The one-dimensional endpoint

Choose a common eigenvector of all single-site X operators. In any correcting extension the compression of each X must be scalar, with scalar equal to the corresponding eigenvalue ±1. Equality in the norm bound forces every vector of the extension into that same eigenspace. The joint eigenspace is one-dimensional, which proves maximality for this endpoint.

## Argument

At the low endpoint a common X eigenvector has extreme expectation for each generator. Any extension would have to remain in the same one-dimensional common eigenspace. Phase and block constructions are sufficient methods. At length 15, tensoring the three-bit repetition code with twelve fixed positive X eigenstates already gives a maximal code of dimension two.

## Checks and comparisons

Verify the joint eigenspace argument at dimension one. For the interior cases cross-check the columns, words and array points against the construction tables.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The bit-flip replay reads the manuscript tables and compares 96 columns, 480 classical words and 160 array points. The model corrects one X error.
