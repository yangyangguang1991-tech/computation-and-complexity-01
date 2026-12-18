# Third-party materials

[CC-01-R029](README.md) · Computation and Complexity, Volume I

The project licenses apply only to material for which the project can grant rights. This repository includes links, comparison notes, compact reproduction inputs and original calculations.

- Papers, preprints and scholarly repositories — Referenced by links and bibliographic records. Obtain the underlying works from their publishers or repositories.
- Problems and public platforms — Citations record comparison points. A reference to a platform is not an endorsement, priority determination or copyright transfer.
- Python, NumPy, SymPy, PDF libraries, Node.js, TeX and PowerShell — External dependencies keep their own licenses. No interpreter, translation model, operating-system installation or third-party software distribution is part of this release.
- Font resources — PDF documents may contain embedded font subsets. Font software rights remain with their owners.
- Creative Commons and MIT texts — Reproduced as license notices. See [CC BY 4.0 legal code](https://creativecommons.org/licenses/by/4.0/legalcode.en) and the [MIT text](https://opensource.org/license/mit).

The [file inventory](PROVENANCE.json) records content categories. A citation is evidence of an external comparison, not a redistribution license. Check external rights separately before adding third-party originals to a public mirror.

## Edge-critical graphs

Olivier Lalonde generated the edge-critical graphs listed in [Brendan D. McKay’s catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html). See also [Lalonde’s generator](https://github.com/lalondeo/gencrit) and [Gordon Royle’s order-ten data at Stony Brook](https://www3.cs.stonybrook.edu/~skiena/combinatorica/graphs/ec10.m). The external catalogues and their software retain their own terms. The release includes an independent generator, the graphs it produces and the mathematical witnesses used in the proof. The comparison uses nine graph6 tables and one order-ten table. The external files are available from their respective sources and are not bundled.

[Source locations and SHA-256 digests](code/anchor_reference_graphs.json) identify the comparison data. The [eleven-vertex isomorphism](code/graph6-witness.json) specifies the vertex map for the cited graph. The two eleven-vertex examples can be verified directly from the constructions without any external download.
