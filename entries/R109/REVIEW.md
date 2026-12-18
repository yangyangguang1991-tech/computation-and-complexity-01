# CC-01-R109 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Let m≥11 and N=2<sup>m-1</sup>. For N physical qubits and detection through weight six, the claimed maximum number of nonzero m-subspace targets hit by one or two errors is N-5.

## Hypotheses and limits

At m=11 the shortest binary translation construction reaching the same count uses 2,037 positions. This length is specific to the binary comparison. Matrix replay gives the lower witness.

## A finite consistency check

At m = 11 one has N = 2<sup>10</sup> = 1024. Check rank 375 leaves 649 logical qubits. Hitting 1019 nonzero targets gives N−5, while the full 11-dimensional binary target space has 2047 nonzero labels. The deficit five is measured from N.

## Argument

At N=1,024 the witness has check rank 375 and 649 logical qubits. It hits 1,019 targets at weight two and misses labels 1,024 through 1,028 in the upper half. The matrix audit and the upper combinatorial enumeration are separate.

## Checks and comparisons

The independent verifier checks the rank-375 matrix, commutation and 4,717,056 labels from one or two sites. It obtains 1,019 hits. Exclusion of a 1,020th hit depends separately on the upper enumeration.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

At m = 11 the witness hits 1,019 targets. The five-unit deficit is relative to the reference count. The binary comparison length is 2,037 only at this parameter.
