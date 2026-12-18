# CC-01-R039 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The best single-edge avoidance factor is the cube root of 5/8. A deterministic three-cycle at one endpoint and a fair mixture of two cyclic moves at the other attain it.

## Hypotheses and limits

The shared-kernel benchmark, the single-edge optimum and the chromatic decay bound are separate comparisons. The interval, transfer and local perturbation arguments apply to the long-run objective.

## The three-step kernel

Let C be a three-cycle and K = (C+C²)/2. Using C³ = I gives K³ = (2I+3C+3C²)/8. Its diagonal is 1/4 and each off-diagonal entry is 3/8. From either state different from the target, avoidance at the next observation three steps later has probability 5/8. The associated per-step factor is its cube root.

## Argument

The second kernel after three steps has diagonal 1/4 and off-diagonal 3/8. At each clock opportunity avoidance is 5/8. A bipartite graph can assign complementary endpoint roles. Odd cycles force a loss under the equality characterization.

## Checks and comparisons

Cube the second transition matrix and sum a row to check the normalization. Examine whether the preferred roles at the two ends of every edge can be assigned around an odd cycle.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Marked permutations give a coarse avoidance bound of 1/16. The sharp two-site value requires the three-step construction and the full spectral comparison.
