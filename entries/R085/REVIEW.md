# CC-01-R085 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Only the m ordinary states share a prior q. The orthogonal exceptional state has prior p, with p+mq=1. Optimizing the priors gives maximum gain about 0.0095945075. Four nonzero decisions after a message may be necessary.

## Hypotheses and limits

The example supplies a lower bound for the unrestricted optimum. No exact value for arbitrary priors follows. The upper argument and the restricted equality cases require separate comparison.

## The orthogonal complement

A maximally entangled two-qubit pure state has a representative given by a unit quaternion after fixing its global phase. Orthogonality to one fixed representative is a single real linear constraint on the other quaternion vectors. They lie in a real space of dimension at most three. The distinguished vector itself need not lie in this subspace. In the four-state example the distinguished rotation has angle π about the north pole. The other three axes are equatorial, separated by 120 degrees. Their common angle lies in (0,π) and its cosine is 10/13 in this example. The restricted maximizing value is approximately 0.77073245909.

## Argument

Separate the special orthogonality calculation from the reduction to at most eight labels in the arbitrary-prior problem. The latter gives the reported global upper bound 0.01610. The determinant correction belongs to the five-active-vertex argument.

## Checks and comparisons

Verify the orthogonality restriction before using the special calculation. For arbitrary priors, check why the support reduction permits at most eight labels.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The rational cosine 10/13 belongs to the illustrative protocol. The restricted maximizing cosine is approximately 0.77073245909.

## Priors and decisions

For m=3 the orthogonal state has prior approximately 0.156335 and each other state has prior approximately 0.281222. The equal-prior model of [R084](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R084) has a different optimum. Four guesses count nonzero decisions conditional on a received message.
