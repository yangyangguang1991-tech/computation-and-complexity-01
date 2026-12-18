# CC-01-R112 · Small maximal distance-six through distance-eight codes

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Asymptotic construction

For each fixed s in {5,6,7}, the minimum size among maximal codes, with purity in the quantum model, is Θ(2<sup>n</sup>/n<sup>s</sup>) for every sufficiently large n. The constructions have distance s+1 and syndrome radius s.

The experiment tests only the seed. The construction also requires a completion step, a derandomization argument and, for the stabilizer variant, simultaneous commutation. No practical length threshold, sharp constant or extension to s≥8 is certified.

The X block of B has full row rank, excluding a nonidentity pure X stabilizer. The finite test checks the zero-tag slice independently of the general completion argument.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R112.pdf) with 29 pages. The [primary argument](R112.pdf#page=3) starts on PDF page 3.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Small maximal distance-six through distance-eight codes*. Computation and Complexity, Volume I, CC-01-R112, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R112) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).
