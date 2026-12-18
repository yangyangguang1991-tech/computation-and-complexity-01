# CC-01-R065 · Adaptive single-qubit tomography in the worst case

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Proposed sharp lower bound

For all n-qubit states, fixed success probability strictly between one half and one and half trace norm error 0<ε≤ε₀<2/(3 π), the proposed copy complexity is Θ(10<sup>n</sup>/ε<sup>2</sup>). Each copy is measured with effects separable across its qubits. Only the classical history passes between copies.

The proposed improvement removes the √n loss in the adaptive lower bound. It needs spectral control, integrability at the cutoff, conditional cancellation of scores and uniform estimates as ε tends to zero. Numerical tests of a finite ensemble do not establish these uniform estimates.

Adaptivity uses the classical history and separable normalized effects on each copy. The sample guarantee is uniform over states at fixed success probability.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R065.pdf) with 22 pages. The [primary argument](R065.pdf#page=3) starts on PDF page 3.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Adaptive single-qubit tomography in the worst case*. Computation and Complexity, Volume I, CC-01-R065, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R065) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).
