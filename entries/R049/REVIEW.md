# CC-01-R049 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Six equiprobable messages, independent erasures at 3/4 and optimal decoding give error(A) - error(B) = 2959011/34359738368 > 0. This refutes Conjecture 55 in the 2018 journal version.

## Hypotheses and limits

The finite counterexample establishes neither the proposed all-length selection rule for five and six messages nor Conjecture 54. In the 2014 Final Report the relevant five/six statement is Theorem 55 on PDF page 29. Theorem 52 there concerns three/four messages. The 2019 BSC correction has a different scope.

## Decoding by distinct projections

Let S be the retained coordinate set and D<sub>C</sub>(S) the number of distinct projections of the six codewords of C onto S. Each nonempty fiber contributes 1/6 to the optimal conditional success probability. At erasure probability 3/4 a given S has probability 3<sup>17−|S|</sup>/4<sup>17</sup>. Thus the error of A minus that of B is the sum of (D<sub>B</sub>(S)−D<sub>A</sub>(S))3<sup>17−|S|</sup> over S, divided by 6·4<sup>17</sup>. The integer difference is 8,877,033. Dividing numerator and denominator by three gives 2,959,011/34,359,738,368. This is strictly positive for the two displayed codes at the stated channel parameter.

## Argument

At length 17, aggregate distinct projections over all 131,072 retained-coordinate masks. A second calculation uses inclusion-exclusion on the 63 nonempty message subsets. The numerators on denominator 103079215104 are 11060999631 and 11052122598.

## Checks and comparisons

The exact counterexample uses six equiprobable messages. Both direct projection enumeration and inclusion–exclusion give the stated gap. The arbitrary-length reduction is a separate proposed argument. In particular the witness does not establish Conjecture 54 or the optimum over nonlinear codes at every length. Compare the 2014 Final Report, Theorem 55 and the discussion following (223).

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The exact difference 2959011/34359738368 contradicts journal Conjecture 55. It gives no conclusion about Conjecture 54. The general-length statements require separate arguments.
