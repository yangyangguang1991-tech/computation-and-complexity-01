# CC-01-R076 · Corner derivatives of a black-box quantum measurement

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Research claim

For fixed mixed derivative order J, T≥J copies per call, absolute error ε T<sup>J</sup> and failure probability α, the proposed expected call cost is Θ(ε<sup>-2</sup> ln(1/α) min(T,ln(1/ε))<sup>2J</sup>). Assume 0<α≤1/4 and sufficiently small normalized ε.

A call receives T copies of the selected state. The chosen state may vary between calls. Total copy use multiplies the call cost by T. Independent choices at every position would define another experiment.

Fix the multi-index, bound the failure probability by one quarter and keep the tensor budget at least the indicated degree. The oracle receives identical tensor factors.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R076.pdf) with 16 pages. The [primary argument](R076.pdf#page=2) starts on PDF page 2.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Corner derivatives of a black-box quantum measurement*. Computation and Complexity, Volume I, CC-01-R076, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R076) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).
