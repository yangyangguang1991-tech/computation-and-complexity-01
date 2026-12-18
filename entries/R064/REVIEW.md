# CC-01-R064 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The proposed nonsymmetric ranks over F2 are 15 and 24, respectively. These count pure terms of a multilinear map.

## Hypotheses and limits

Feasible supports give upper bounds. Ruling out 14 and 23 requires the lower argument and complete orbit coverage, including the 14,580-support step. This cost does not count arithmetic gates with shared subexpressions.

## Adding the trace coordinate

The trace pairing of a finite field extension is nondegenerate. Sending an output c to the functional z ↦ Tr(cz) is therefore an invertible linear map into the dual. Applying it to a decomposition and applying its inverse in the opposite direction preserve the number of simple terms. No symmetry of the factors is needed.

## Argument

The trace pairing adds one coordinate. For the upper bounds test the parity of coordinatewise avoidance on all 729 and 2,187 nonzero tuples of lengths six and seven. Zero inputs vanish separately. The rank verifier records the contraction, support and orbit calculations.

## Checks and comparisons

Check the two tuple counts as powers of three. Verify the parity test after adjoining the trace coordinate and account for the tuples containing zero separately.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The contraction obstruction uses distances between supports. The 24-term construction gives a separate upper witness over all nonzero inputs.
