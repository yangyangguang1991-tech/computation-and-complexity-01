# Programs and data for R029

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [anchor_anchor_checks.json](anchor_anchor_checks.json) — Data or expected output
- [anchor_catalogue_checks.json](anchor_catalogue_checks.json) — Data or expected output
- [anchor_checks.json](anchor_checks.json) — Data or expected output
- [anchor_critical.json](anchor_critical.json) — Data or expected output
- [anchor_reference_graphs.json](anchor_reference_graphs.json) — Comparison sources, checksums and a second cover
- [anchor_ring.json](anchor_ring.json) — Data or expected output
- [anchor_ring_thresholds.json](anchor_ring_thresholds.json) — Data or expected output
- [anchor_single_anchor.json](anchor_single_anchor.json) — Data or expected output
- [anchor_witness.json](anchor_witness.json) — Data or expected output
- [check_anchor_catalogues.cjs](check_anchor_catalogues.cjs) — Node.js
- [check_covering.cjs](check_covering.cjs) — Node.js
- [finite-check.json](finite-check.json) — Data or expected output
- [generate_critical.cjs](generate_critical.cjs) — Node.js
- [verify_anchor.py](verify_anchor.py) — Python
- [verify_anchor_rings.py](verify_anchor_rings.py) — Python
- [graph6-witness.json](graph6-witness.json) — Explicit isomorphism for the eleven-vertex graph

## Edge-critical graphs

Olivier Lalonde generated the edge-critical graphs listed in [Brendan D. McKay’s catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html). See also [Lalonde’s generator](https://github.com/lalondeo/gencrit) and [Gordon Royle’s order-ten data at Stony Brook](https://www3.cs.stonybrook.edu/~skiena/combinatorica/graphs/ec10.m). The external catalogues and their software retain their own terms. The release includes an independent generator, the graphs it produces and the mathematical witnesses used in the proof. The comparison uses nine graph6 tables and one order-ten table. The external files are available from their respective sources and are not bundled.

[Source locations and SHA-256 digests](anchor_reference_graphs.json) identify the comparison data. The [eleven-vertex isomorphism](graph6-witness.json) specifies the vertex map for the cited graph. The two eleven-vertex examples can be verified directly from the constructions without any external download.
