# CC-01-R008 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

Local Cliffords are free, wires are fixed, there are no ancillas and other generator images are free. For odd n the tree cost is 2(n-1) and the complete-graph cost is 3(n-1)/2. Even n is impossible.

## Hypotheses and limits

The symplectic product of global X and Z is n modulo two. On complete hardware new support and new local anticommutation require separate gates. The extension uses the CNOTs a → b, c → a and b → c in that order. Both costs vanish for n=1.

## Rank across a fixed cut

Split the binary symplectic coordinates into the two components of a deleted tree edge. Write the current transformation in blocks A,B,C,D. A crossing CNOT has off-diagonal blocks of rank one. After left multiplication the upper-right block is A′B+B′D, of rank at most rank(B)+1. The opposite direction is identical. A gate internal to a component cannot increase either rank. For a bare CNOT the rank of the entire matrix minus the identity is two.

## Argument

The full binary symplectic matrix of CNOT minus identity has rank two. Fix one tree cut and restrict the two source columns to the side opposite the root. Each crossing changes at most one row in this direction. The rank must rise from zero to two on every cut. Reversing two-leaf or two-edge pruning uses four gates per restored pair with local normalization.

## Lifting a path of local types

After every two-site rotation, the local Clifford used to normalize the two selected labels must also act on all other generator columns. This produces one symplectic map for the whole physical circuit. Pruning removes two leaves, or a leaf and its one-child parent away from the root. Reversal restores the removed vertices using only tree edges. The all-to-all converse counts gains in support and in local anticommutation separately. A gate that adds a new occupied site cannot also increase the number of locally anticommuting sites by two.

## Checks and comparisons

The finite calculation checks the two three-site extensions with local phase and Hadamard gates free. For the lower bound take the directed cross-block from the root component to its complement. A crossing CNOT changes at most one output row of this block. The global rank of S−I for an isolated CNOT is two.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The proof counts rank crossing a specified tree cut. One controlled-NOT increases the directed cross block by at most one.
