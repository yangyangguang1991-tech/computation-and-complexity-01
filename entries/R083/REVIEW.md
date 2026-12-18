# CC-01-R083 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

At unrestricted probe brightness, fixed positive E and fixed finite output dimension q≥2, with 0<α≤1/4, put K=16E/ε<sup>2</sup> and A=ln(1/α). The proposed expansion is ln(T/A)=K+rₘᵢₓ √(K)+o(√(K)).

## Hypotheses and limits

The two-band certificate supplies a lower witness. The asymptotic reduction and the specified exchange transition have separate hypotheses. The best general mixing coefficient is not obtained by rounding the example.

## The high-number tail

At K = 16E/ε², a state with mean photon number at most E assigns weight at most ε²/16 to numbers at least K. This follows directly by summing the energy over that event. The full trace distance from the normalized low-number projection is at most ε/2 by purification. Two such truncations can therefore consume an error budget ε. The single-band problem uses lower and upper certificates. In the two-band construction the integer table permits a separate recomputation. The three-band perturbation and the dual for arbitrary finite mixtures concern different feasible sets.

## Argument

The single-band extremum lies between 1.278 and 1.286. A two-band construction exceeds 1.31067875. The independent integer check takes the coefficient list from optics_analytic_pair.py and controls the truncation at degree 238000.

## The illumination cap

A hard limit on the brightness of each coherent probe and an average constraint on an entire schedule impose different feasible sets. A second-order expansion for one input mode also requires its own assumptions on the photon bands. It cannot be substituted for a leading-order theorem for arbitrarily many fixed modes.

## Checks and comparisons

The replay evaluates 238,000 degrees, with scaled squared-norm ceilings 998886054025 and 999620773315 in units of 10<sup>-12</sup>. The tail norm upper bound is 0.929. The two-band witness gives an attainable improvement.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The pointwise displacement estimate and Gram spectrum are included. The two-band coefficient is a lower witness and does not identify the variational optimum.

## Error certificate

The secondary audit uses a uniform spectral interval [1/70, 2] for degrees at least 16 on the supplied tables. The transfer bound of 24√(N+1) gives integer error below 10<sup>32</sup> at N=238000. The primary argument controls its recurrence separately from degree 144.
