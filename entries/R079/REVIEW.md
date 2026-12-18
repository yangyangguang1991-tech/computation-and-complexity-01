# CC-01-R079 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Assume each side permits a nonconstant output. On each side set U=min(q,D), V=min(kq,D), K=UV. Take W=min(U<sub>a</sub>,U<sub>b</sub>) min(V<sub>a</sub>,V<sub>b</sub>). The proposed threshold requires n<sup>2</sup> K<sub>a</sub>, m<sup>2</sup> K<sub>b</sub> and nmW all of order at least D<sup>4</sup>/ε<sup>4</sup>.

## Hypotheses and limits

Each side is internally homogeneous. The model uses simultaneous one-way messages without preshared entanglement. The conclusion is restricted to homogeneous pairs.

## Crossed bottlenecks

For D ≥ 4 take the coordinates (1,4) and (2,2), realized by (q,k) = (1,4) and (2,1). Both capacities are four. The product of the two coordinatewise minima is two. Replacing this product by the smaller capacity would overestimate the common resource by a factor of two.

## Argument

Pair the two coordinate minima before multiplying. When one side has full-state access this reduces to the full-access product condition. Separate one-side capacities can miss a crossed bottleneck.

## Checks and comparisons

For unequal resources take both coordinate minima across the two sides before forming their product. Evaluate the one-sided full-state case directly.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Each side must permit a nonconstant output. The two-budget proof computes the normalized kernel and covariance for reference registers shared across batches.
