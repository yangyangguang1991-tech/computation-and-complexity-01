# CC-01-R030 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

We give the setting numbers for third, fourth and fifth neighbors. For fourth neighbors and n≥10 the answer is eleven if 5 divides n and twelve otherwise.

## Hypotheses and limits

Small complete cycles need separate treatment. Reusing a common orbit table does not give independent searches. The separate row-hitting reconstruction is included. The higher-neighbor statements are partial.

## The divisibility obstruction

If every optimal cyclic labeling satisfies a recurrence x<sub>i+5</sub> = x<sub>i</sub>, it is constant on the residue classes modulo gcd(n,5). For n coprime to five there is just one class. Identical adjacent site labels cannot realize unequal axis pairs. Thus a forced period five would exclude those lengths. The implication uses the period restriction, not merely the existence of a periodic construction.

## Argument

For third neighbors nine rows force period four. At ten rows the first nonzero residue lengths modulo four are 29, 22 and 27. Inserting four steps propagates each class. For fifth neighbors and n≥12 all lengths 6a+7b admit twelve rows. The remaining lengths are 15,16,17,22,23,29.

## Checks and comparisons

The distinct row-hitting program independently reconstructs the base objects for its documented cycle lengths. A shared base file used by two solvers alone cannot establish independence.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The five-neighbor calculation checks 4,330 ordered starts and 6,640 arcs, including the return row permutations in the six exceptional components.
