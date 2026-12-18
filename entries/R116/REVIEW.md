# CC-01-R116 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For fixed b the common variance and second-moment base C<sub>b</sub> is the maximum over block sizes j≤b and pure j-qubit states of Gamma(T<sub>j</sub>)<sup>1/j</sup>. The unrestricted base is the supremum over b.

## Hypotheses and limits

The report remains unbiased on all states. The finite algebraic characterization carries no efficiency claim. It need not select the largest allowed block, and C∞ is still unknown.

## Products of block bounds

If a block of size j contributes at most C<sub>b</sub><sup>j</sup> and the functional multiplies on tensor products, a partition with sizes j₁,…,j<sub>m</sub> summing to k contributes at most C<sub>b</sub><sup>k</sup>. Taking a convex mixture preserves this estimate whenever the optimized functional is convex. A common partition for every component is unnecessary in that step.

## Argument

Each pure component can choose its own partition. Gamma multiplies across tensor products. Repetition, truncation and a return to a physical observable are required for the lower bound. A bounded mean changes the second moment by at most one.

## Checks and comparisons

Check multiplicativity on tensor products and allow the partition to depend on the component of the mixture. Verify that the truncated construction yields an admissible observable.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Taking the adjoint induces a conjugate-linear antiunitary involution. The optimization uses the real Hermitian subspace.
