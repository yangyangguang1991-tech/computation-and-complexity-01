# CC-01-R029 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

For local product Pauli settings the first possible strict advantage is at eleven vertices. The supplied 26-edge example uses ten rows against eleven.

## Hypotheses and limits

Minimality refers to vertex count only. Neither the edge count nor uniqueness follows. The supplied graph catalogue and fixed-edge computations are finite evidence. The generators and their input data are included. Exhaustiveness also relies on the stated reduction to critical graphs.

## Size of the covering test

There are nine ordered axis pairs for each of 26 edges. The incidence test must therefore check 234 different edge-word pairs. A ten-row solution gives ten observations per edge. Surjectivity on an edge forces eight words to occur once and the remaining word twice. This multiplicity condition can be tested edge by edge.

## Argument

The ten columns of settings transposed to site labels cover 234 edge-pattern requirements. Three triangle chains constrain a four-coloring. The exclusion below order eleven reduces to 215 noncomplete critical graphs of orders 7 through 10, split as 1, 3, 24, 187. Normalize a fixed edge and search compatible row partitions.

## Scope of minimality

The lower bound uses the critical-graph catalogue and an exhaustive check of normalized representatives on a fixed edge. The eleven-site example can be tested directly by checking its 26·9=234 requested patterns. The assertion of minimality concerns the number of vertices. It gives no uniqueness or minimum-edge claim. Ternary covering arrays enter as a known comparison object.

## Checks and comparisons

The catalogue contains 215 critical graphs. For row budgets ten, eleven and twelve the numbers of normalized fixed-edge representatives are 1, 4 and 10. The reported search size is 4,697,164 nodes. Distinguish the reference graph data from the generated search inputs.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

The ten-row example repeats XZ in rows three and ten. The bundled generation and exclusion programs distinguish catalogue generation from the search on 215 critical graphs.
