# CC-01-R062 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For s,m≥2 the stated multilinear rank of s-input multiplication in the degree-m extension over F<sub>q</sub> is at least s(m-1)+1. The proposed equality criterion is q≥s(m-1).

## Hypotheses and limits

The interpolation construction is standard. The converse requires rigidity up to the allowed input and output basis changes and a proof of necessity. The upper construction alone does not prove either.

## The interpolation length

Represent each input by a polynomial of degree at most m−1. Their product has degree at most D = s(m−1). Evaluation at D+1 distinct projective points determines it, with evaluation at infinity meaning the leading coefficient in the degree-D homogenization. Each evaluation is one product of linear forms. Reduction modulo the irreducible polynomial is linear, so q ≥ D suffices for this construction.

## Argument

Multiply polynomials of degree below m and interpolate through degree s(m-1). The projective line has q+1 points including infinity, which covers the endpoint. Necessity uses a common line forced by preservation of affine bases.

## Checks and comparisons

Count the evaluation points needed for interpolation including the point at infinity. Check the common-line argument in the equality case independently of the construction.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Applying a different linear functional to each row preserves the determinant expansion. The projection equality argument is included in this entry.
