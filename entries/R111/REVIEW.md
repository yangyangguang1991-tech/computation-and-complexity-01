# CC-01-R111 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix 1≤s≤7 and δ>0. Let D count nonzero short errors and (1+δ) log₂ D≤a≤n. With high probability the minimum total size among inclusion-maximal correcting extensions retaining the random initial code is Θ(2<sup>n</sup>/D), with purity required in the quantum model.

## Hypotheses and limits

The comparison with deletion alone, of order 2<sup>n</sup> ln n/D, additionally assumes a≤n<sup>1-ε</sup> for fixed ε>0. The objective is total size among maximal extensions. Commutation conditioning requires a local avoidance argument.

## Size of the initial code

With a independent binary checks the initial size is 2<sup>n−a</sup>. From a ≥ (1+δ)log₂D it follows that 2<sup>n−a</sup>/(2<sup>n</sup>/D) ≤ D<sup>−δ</sup>. Thus the initial size is negligible on the proposed scale when D diverges. Retaining the initial code is a separate structural constraint.

## Argument

Use the stated random linear or commuting-check ensemble with the purity condition. Here D is the sum of C(n,j) nu<sup>j</sup> through s, starting at j=1. The expected number of short-kernel violations is controlled by D times 2<sup>-a</sup>.

## Checks and comparisons

Count the short nonzero vectors before estimating the expected number of violations. Check how conditioning on purity changes the sampling law.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Distinct nonzero binary labels are pairwise independent as linear constraints. The auxiliary growth parameter diverges while the bound holds with high probability.
