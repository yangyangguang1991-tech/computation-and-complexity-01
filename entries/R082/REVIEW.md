# CC-01-R082 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Fix finitely many input modes, finite output dimension at least two, energy E>0 and fixed risk 0<α≤1/4. With full trace norm error ε the proposed leading terms of ln T are 16E/ε<sup>2</sup> at unlimited brightness and 32E ln(1/ε)/ε<sup>2</sup> at a fixed positive peak.

## Hypotheses and limits

Equivalence of logarithms leaves subleading exponential factors undetermined. The single-mode refinement below cannot supply the entire multimode leading-order proof.

## Peak restriction and logarithmic scale

A positive fixed peak restricts the admissible probes, so it cannot reduce the optimal query count. The quotient of the proposed leading logarithms is 2 ln(1/ε), diverging as ε decreases. This comparison is for fixed positive energy and fixed risk. It does not assert a uniform expansion when the peak also varies.

## Argument

The two schedules use different allowed illumination. A per-query peak, a bound on average illumination and an input signal-energy constraint impose different feasible sets. A known exchange family gives a useful comparison problem.

## Checks and comparisons

Compare the energy of an individual query with the average across the schedule. In the lower bound, identify which channels are known and which are available only through queries.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The weighted coherent analysis is included with its multimode truncation and recovery argument. The leading equivalent fixes the mode count, energy, output dimension and risk.
