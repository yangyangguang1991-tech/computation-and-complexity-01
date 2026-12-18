# CC-01-R068 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Among the specified grouping recursions processing at most six inputs per step, the proposed optimal growth root solves λ<sup>6</sup>=18+3 λ and is about 1.687126.

## Hypotheses and limits

An improved finite length, optimality within the restricted recursion and unrestricted asymptotic growth are three different statements. Only the middle one has this optimality claim.

## The positive growth root

The polynomial x⁶−3x−18 is negative at one and positive at two. Its derivative 6x⁵−3 is strictly positive on [1,∞), and the polynomial is negative throughout [0,1]. Hence the positive root is unique. Comparing a proposed recursion against this root requires its own list of admissible splits.

## Argument

Local group enumeration and equivalence reduction produce expansion splits 3,6,18. Verification must keep the output position marked and quotient only by the permitted coordinate and symbol actions.

## Checks and comparisons

Keep the output coordinate distinguished when enumerating orbits. Substitute the three resulting expansion sizes back into the restricted recursion.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The recursive bound excludes cross-branch reuse and cancellation. The surviving six-step cost vector is (18,3,0,0,0,0).
