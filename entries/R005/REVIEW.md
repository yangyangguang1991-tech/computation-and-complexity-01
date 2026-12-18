# CC-01-R005 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For three qubits the all-to-all and path minima are 4 and 5. For four they are 6 and 7. The specified two-axis class on a path costs 8.

## Hypotheses and limits

Free local Cliffords and no ancilla. Input quotienting does not allow free rewiring. All-to-all costs also follow by filtering CliffordOpt. The general path constructions give upper bounds 4n-7 for odd n and 4n-8 for even n in their respective ranges.

## Monotonicity in the hardware graph

An admissible circuit on a path is also admissible on the complete graph. Consequently the path minimum cannot be smaller. A lower bound proved only for circuits with two prescribed axes applies to that restricted class. It does not exclude a shorter circuit after the restriction is removed.

## Argument

A breadth-first search stores unordered images of nondegenerate single-site symplectic planes. On four sites there are 1,523,200 states. The 4,536 optimum states of score 449 form orbits of sizes 648 and 3,888. The path first reaches 1,296 at depth seven, then 3,240 at depth eight.

## What the enumeration proves

The quotient has 1,523,200 unordered orthogonal decompositions. Of these, 4,536 attain 449, split as 3,888 and 648. Reaching 449 by breadth-first search proves a minimum distance to that value only after all smaller distances are excluded. The separate score enumeration establishes global optimality. At the middle cut the seven-gate witness has rank three, whereas the reversed dual-axis circuit has rank four. Since local changes multiply the block by invertible matrices, the two cannot be locally equivalent. The comparison with the CliffordOpt database concerns all-to-all costs. The path distances require fixed wires.

## Checks and comparisons

The gate witnesses and orbit counts answer different questions. Run the breadth-first search separately for each topology in a temporary copy. Orbit sizes need not equal the number of states at a given depth.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Scores 99 and 449 have chain minima five and seven. The 648-state orbit requires eight. Distances refer to the quotient by input names.
