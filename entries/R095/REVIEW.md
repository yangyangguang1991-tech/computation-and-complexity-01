# CC-01-R095 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Accept d,d+2,...,2N-d for d in {2,3,4,5} and N≥d. The stated exact adaptive quantum, nonadaptive quantum and deterministic classical costs are N, 2N-1 and 2N.

## Hypotheses and limits

The classification through positive even lengths up to 36 is separate. The figure 66,190 is the manuscript's exclusion count. The enumeration scripts have their own hashes and are not represented as independently rerun.

## A classical adversary

Answer the first 2N−1 distinct queries with a consistent string of weight d−1, postponing the final bit. Its two completions have weights d−1 and d, of opposite acceptance status. This strategy works against an adaptive deterministic query order because the answers may be assigned in the order new coordinates are queried. Thus all 2N bits can be necessary. The subset-count calculation uses eigenvalues to obtain the squared lengths. A second derivation starts at terminal zeros and works backwards with pointwise evaluation, finite differences and inverse query transformations. The six parameter exclusions in the finite classification are proof obligations in their own right.

## Argument

At d=N=2 only weight two is accepted, with costs 2,3,4. Fourier degree bounds the adaptive cost from below. Last-bit sensitivity addresses the classical lower bound. Constructions provide the other direction.

## Checks and comparisons

The certificate and its numerical output concern a finite exclusion. The count of 66,190 is a reported value. The analytic part requires separate scrutiny.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The finite exclusions for five groups use exact rational arithmetic. The all-length consequences also require the analytic recurrence.

[Paper 0005](papers/0005/main.pdf) treats the six pairs with 13 ≤ m < N ≤ 16 in 15,772 tests. [Paper 0008](papers/0008/main.pdf) treats N = 18 and 13 ≤ m ≤ 17 in 66,190 tests.
