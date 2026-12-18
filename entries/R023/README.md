# CC-01-R023 · Two-axis capacity and concentration of Bell pairs

Information and Computation: Classical and Quantum · **Computation and Complexity, Volume I · v1.0.0**

**Yang-Guang Yang** · [ORCID 0000-0001-9236-7544](https://orcid.org/0000-0001-9236-7544) · First edition

## Research claim

Family A requests X and Z on each site and XX, XZ and ZX on each pair. Family S adds all ZZ requests. For at least three sites this costs exactly one additional setting in the hardware model.

The exchange preserves site count, row count and feasibility on the hardware. It can change individual rows. The unrestricted common-eigenbasis version uses the middle binomial coefficients of k and k-1.

The labels must intersect in pairs. A strict inclusion gives one extra X label at the larger set. The extra-row conclusion starts at three sites and the even capacity formula at four rows.

## Read and check

- [Entry manuscript](article.pdf) and [XeLaTeX source](article.tex)
- [Full reading copy](R023.pdf) with 24 pages. The [primary argument](R023.pdf#page=3) starts on PDF page 3.
- [Evidence and page map](EVIDENCE.md) and [reproduction instructions](REPRODUCE.md)
- [Review notes](REVIEW.md) and [comparison sources](REFERENCES.md)
- [Entry metadata](ENTRY.json), [checksums](SHA256SUMS.json) and [provenance](PROVENANCE.json)

Run `python -B verify.py` in this directory for file checks. Use `python -B compute.py` for the designated calculations. This entry contains all its local evidence and needs no other entry.

## Citation and rights

Yang-Guang Yang. *Two-axis capacity and concentration of Bell pairs*. Computation and Complexity, Volume I, CC-01-R023, first edition v1.0.0. [Repository entry](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R023) · [Citation metadata](CITATION.cff).

[CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the original manuscript and data. [MIT](LICENSES/MIT.txt) covers the code. See [rights and disclosures](RIGHTS.md) and [external notices](THIRD_PARTY.md).

The [exact almost-intersecting enumeration](code/almost_intersecting_exact.py) supplies the finite set-system check alongside the projection calculation.
