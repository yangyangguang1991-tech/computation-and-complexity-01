# CC-01-R014 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Replacing an edge by a path of three edges adds one to the unweighted independence number and at most one to the quantum bound. Iteration gives odd path lengths.

## Hypotheses and limits

The nine-vertex witness gives a lower bound on the quantum value. Minimality and an exhaustive continuous weight diagram remain unproved. Unweighted equality need not propagate to every weighting.

## Subdividing an edge

Replace uv by the path u,x,y,v. An independent set of the old graph can take one new vertex, chosen opposite any selected endpoint. In the other direction, if both endpoints occur then neither internal vertex occurs and one endpoint can be discarded. Otherwise at most one internal vertex must be discarded. These two maps prove the classical increment exactly.

## Argument

With endpoint weights p,q and inner weights a,b the sharp universal increment is max(a,b,min(p,q)). Equal inner weights T at least min(p,q) give the exact classical increment T. Endpoint and interior examples certify sharpness in different regimes.

## The role of weights

Equal weights and arbitrary nonnegative weights lead to different assertions. The nine-vertex construction has equality at unit weights and a strict gap at the supplied positive weights. The induced complement of a seven-cycle rules out a three-coloring. Thus the example does not decide the assertion for three-colorable graphs. The explicitly given state gives a feasible quantum value, without proving that every such witness is optimal.

## Checks and comparisons

Test the bound when one interior weight vanishes and when both equal the threshold. In the sharpness argument, track whether the old endpoints can be used together.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The inserted pair anticommutes. The nine-vertex witness exceeds 41 by 88727791/101465329. Optional optimization supplies candidates only.
