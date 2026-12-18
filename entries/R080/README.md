# CC-01-R080 · Number of coherent settings needed for extrapolation

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Research claim

Put H = ln(1/η) and n = max(1,H/ln(e+H/L)), where η is the error and L is the brightness cap. With d fixed modes, a list serving every energy budget at a sufficiently large fixed error multiplier requires order n<sup>2d</sup> settings. Fixing positive E and a positive brightness cap in advance gives order n<sup>d</sup> ln n.

Quantifier order is essential. The universal list is selected before E is known. The setting count does not include repeated calls needed to estimate outputs.

The universal and fixed-energy settings bounds use sufficiently large constant multipliers. The count excludes repeated samples at a setting.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R080.pdf) with 89 pages. The [primary argument](R080.pdf#page=2) starts on PDF page 2.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Number of coherent settings needed for extrapolation*. Computation and Complexity, Volume I, CC-01-R080, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R080) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).
