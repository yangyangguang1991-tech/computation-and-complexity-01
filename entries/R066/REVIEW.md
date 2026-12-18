# CC-01-R066 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Allow any matching of at most m disjoint pairs per copy, with no graph restriction. The proposed criterion for the order 8<sup>n</sup>/ε<sup>2</sup> is n-2m=O(√(n)). Fixed blocks have a separate product design formula. Use half trace norm and 0<ε≤ε₀<2/(3π).

## Hypotheses and limits

The hardware matching family must be downward closed. The exact design functional and the constant multiplying sample complexity are distinct. A bound for a fixed weight and budget alone does not imply a uniform estimate in both parameters.

## Cost of a fixed matching

A uniform two-qubit stabilizer basis contains three of the fifteen nonidentity labels. Symmetry gives inclusion probability 1/5 for each. The sum of reciprocal probabilities, including the identity, is 76. For independent matched pairs and singletons the sum factorizes as 76<sup>m</sup> 10<sup>n−2m</sup>. Removing the global identity subtracts one.

## Argument

For a pair the design factor is 1+15 times 5 = 76. Fixed complete pairing therefore gives 76<sup>n/2</sup>-1. At m=0 it is 10<sup>n</sup>-1. In the variable model a pair may be split. Using only complete Bell bases would lose all odd weights.

## Pairing restriction

The measurement budget counts pairs within each copy, so at most 2m sites may participate in joint measurements. The variable n−2m counts sites left over when the budget is exhausted. A fixed pairing of the same sites on every copy imposes an additional restriction and is outside the changing-matching criterion.

## Checks and comparisons

Evaluate the design cost at zero and at complete pairing. Check whether splitting a pair is permitted before comparing a variable design to a fixed one.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

All submatchings of the complete graph are allowed. Submatchings of a single fixed matching define a different design problem.
