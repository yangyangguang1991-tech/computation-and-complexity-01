# CC-01-R008 · Spreading two Pauli generators on a tree

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Corrected proof

Local Cliffords are free, wires are fixed, there are no ancillas and other generator images are free. For odd n the tree cost is 2(n-1) and the complete-graph cost is 3(n-1)/2. Even n is impossible.

The symplectic product of global X and Z is n modulo two. On complete hardware new support and new local anticommutation require separate gates. The extension uses the CNOTs a → b, c → a and b → c in that order. Both costs vanish for n=1.

The proof counts rank crossing a specified tree cut. One controlled-NOT increases the directed cross block by at most one.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R008.pdf) with 9 pages. The [primary argument](R008.pdf#page=3) starts on PDF page 3.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Spreading two Pauli generators on a tree*. Computation and Complexity, Volume I, CC-01-R008, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R008) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).
