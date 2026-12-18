# CC-01-R013 · Review and limits

[Entry](README.md) · [Evidence](EVIDENCE.md) · [Reproduction](REPRODUCE.md)

## Result

The normalized exponent for quantum h-bar-perfect graphs is either 1/2 or 2/3. The latter is equivalent to including every three-colorable graph, equivalently every member F<sub>N</sub> of the three-basis family for all N.

## Hypotheses and limits

The quantifier over N is essential. Three bases do not amount to three finite examples. Floating searches at N=5 and 6 settle neither closure nor the exponent.

## Realizing a coloring

Use one coordinate for each edge and an additional private coordinate for each vertex. Give a vertex its color Pauli on incident edge coordinates, identity elsewhere on the edge set, and X on its private coordinate. Two adjacent vertices have a single common nonidentity position and distinct axes there. Nonadjacent vertices commute, and the private coordinates prevent any coincidence of labels.

## Argument

H(r,s) partitions vertices into s cliques and r-s stable sets. A weighted eight-vertex witness reaches 1327/441 > 3 and rules out the three types with a clique. For the remaining type, give each edge a coordinate and each vertex a private coordinate. Assign X, Y or Z according to its color to embed the graph.

## Finite tests and the remaining universal question

In the three-basis reduction a finite list of tests at small dimensions does not establish inclusion of all three-colorable graphs. For a finite obstruction the relevant checks are pairwise Pauli commutation and the strict rational gap. The blocker counts 12 and 35 for the five-cycle and the eight-vertex control graph can be checked by enumerating constraint bases. A positive control demonstrates sensitivity to a violation. It gives no conclusion on untested directions.

## Checks and comparisons

Check the eight-vertex witness against its weights and each of the three partitions containing a clique. The remaining class of three-colorable graphs requires a separate argument.

For supporting documents see the [references](REFERENCES.md). The classification describes the content of this entry. It implies no certification of priority or external peer review.

## Verification and scope

Assign private coordinates according to the color class in the injective embedding. The exponent lies between one half and two thirds. The eight-vertex input is attributed separately.
