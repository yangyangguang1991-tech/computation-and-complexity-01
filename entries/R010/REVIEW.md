# CC-01-R010 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Three arbitrary-angle rotations always permit one Clifford probability law for all squared Pauli transfers. Four may fail on two or more qubits. Weights are nonnegative and sum to one.

## Hypotheses and limits

A single qubit always permits replacement. This is a fixed-angle statement. T counts, angle averages and endpoint minors are separate questions. Drury gives a general obstruction. Priority for a minimal construction is unassigned.

## Separation of paths

Label Pauli operators modulo phase by binary vectors. Branches differing on a nonempty set of linearly independent axes have distinct final labels, since the sum of the axes in their symmetric difference cannot vanish. Thus squaring the amplitudes adds probabilities without interference. Dependence of the axes removes this implication.

## Argument

Independent axes separate paths. Rank one combines rotations. A nondegenerate plane reduces to a logical qubit, while a commuting plane has at most two active distinct axes per input. For IZ, XY, ZX, YI at equal angles the feasible values of cos<sup>2</sup>(2 θ) form [0,1/3] together with 1/2 and 1.

## Comparison with the classical obstruction

Drury’s classical counterexample already excludes a general common probability mixture. The restriction to a bounded sequence of rotations requires separate analysis. For at most three Pauli rotations the argument permits arbitrary angles and arbitrary register size. A single distribution must match all the squared transfer entries, including entries in different input columns. A distribution chosen independently for each input would change the question.

## Checks and comparisons

Classify the axes by their binary rank and the restriction of the symplectic form. Check that one distribution of replacements must work for all Pauli inputs simultaneously.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The separating functional uses the joint squared-transfer matrix, with spectator columns fixed. Its gap at 9/25 is 224/15625.
