# CC-01-R053 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For a fixed prime power q and fixed 0<p<1, let m=np+O(√n) as n tends to infinity. With q<sup>m</sup> rows, the mean coverage of independent uniform rows eventually exceeds the optimum single linear block for q=2,3. The comparison reverses for q≥4.

## Hypotheses and limits

The reverse mean comparison does not preclude a better specific table. The comparison depends on a uniform error estimate for the optimal single-block expansion. Multiple blocks remain open.

## The central layer

When j = m and the number of rows is q<sup>m</sup>, the independent-row miss probability is (1−q<sup>−m</sup>)<sup>q<sup>m</sup></sup>. It converges to exp(−1). This limit alone has no dependence on the field size. A comparison of signs for different alphabets must include the neighboring layers and the linear rank distribution.

## Argument

At a j-position request the independent miss probability is (1-q<sup>-j</sup>)<sup>q<sup>m</sup></sup>. Normalizing by central binomial layer mass gives approximate differences 0.332747, 0.025632 and -0.083705 for q=2,3,4.

## Checks and comparisons

Weight the miss probabilities of the two schemes by the same layer masses. Verify the change of sign between q=3 and q=4 with the same normalization.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The enclosed rank-tail comparison controls each critical layer. Summation over a logarithmic window costs one additional logarithmic factor.
