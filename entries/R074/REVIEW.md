# CC-01-R074 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

With n homogeneous compressed copies on one side and m full samples on the other, unknown-state equality additionally needs nm of order at least D<sup>4</sup>/(K ε<sup>4</sup>). Each one-sided threshold still applies. Use independent star links, kq≥2 and full trace norm error 0<ε≤1/16384.

## Hypotheses and limits

Fixed bounded error, simultaneous one-way messages and no feedback. Independent links are allowed only in the corresponding assisted model. Correlations for the necessity argument need separate verification.

## The full-access limit

Set K = D² in D⁴/(Kε⁴). The product threshold becomes D²/ε⁴. If each side separately has at least a constant times D/ε² samples, multiplication already gives this bound. The product condition can impose a further constraint away from this endpoint.

## Argument

At K=D<sup>2</sup> the individual D/ε<sup>2</sup> thresholds imply the product condition. At K=D and m of order D/ε<sup>2</sup> it forces n of order D<sup>2</sup>/ε<sup>2</sup>. Under private randomness the proposed threshold instead uses the smaller effective budget sum, of order D<sup>3</sup>/ε<sup>2</sup>.

## Checks and comparisons

Substitute both endpoint values of K into the product condition. Identify which random choices are shared before using either private-randomness bound.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The centered quadratic statistic averages swaps over distinct pairs. Worst-case certification and the public-randomness comparison have different hypotheses.
