# CC-01-R029 · References and comparisons

[Entry](README.md) · [Evidence](EVIDENCE.md)

The catalogue contains 215 critical graphs. For row budgets ten, eleven and twelve the numbers of normalized fixed-edge representatives are 1, 4 and 10. The reported search size is 4,697,164 nodes. Distinguish the reference graph data from the generated search inputs.

1. Kiara Hansenne, Rui Qu, Lisa T. Weinbrenner, Carlos de Gois, Haifei Wang, Yang Ming, Zhengning Yang, Paweł Horodecki, Weibo Gao, Otfried Gühne. *Optimal Overlapping Tomography*. <https://arxiv.org/abs/2408.05730>
2. Sebastian Raaphorst. *Variable strength covering arrays*. <https://www.collectionscanada.gc.ca/obj/thesescanada/vol2/OOU/TC-OOU-23684.pdf#page=74>
3. Sebastian Raaphorst. *Variable strength covering arrays*. <https://ruor.uottawa.ca/handle/10393/23684>
4. Brendan D. McKay. *Combinatorial data. Graph catalogues*. <https://users.cecs.anu.edu.au/~bdm/data/graphs.html>
5. Karen Meagher. *Covering arrays on graphs: qualitative independence graphs and extremal set partition theory*. <https://arxiv.org/abs/math/0701553>
6. Karen Meagher. *Covering arrays on graphs: qualitative independence graphs and extremal set partition theory*. <https://www.site.uottawa.ca/~lucia/grads/karen/KarenThesis.pdf>
7. Karen Meagher and Brett Stevens. *Covering arrays on graphs*. <https://doi.org/10.1016/j.jctb.2005.03.005>
8. C. D. Godsil and M. W. Newman. *Independent sets in association schemes*. <https://arxiv.org/abs/math/0311535>
9. C. J. Colbourn, G. Kéri, P. P. Rivas Soriano and J.-C. Schlage-Puchta. *Covering and radius-covering arrays: constructions and classification*. <https://old.sztaki.hu/~keri/arrays/Colbourn_Keri_Rivas-Soriano_Schlage-Puchta.pdf>
10. Bruna G. M. Araújo, Márcio M. Taddei, Daniel Cavalcanti and Antonio Acín. *Local quantum overlapping tomography*. <https://arxiv.org/abs/2112.03924>

A citation identifies a source, a comparison or a question. The inclusion of a statement in this collection does not establish its priority. Consult the version cited in each proof for the precise hypotheses. External works retain their original terms.

## Articles in this collection

- [CC-01-R026 · Three-axis readout with Bell measurements](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R026)

## Attribution and scope

Cotler and Wilczek introduced quantum overlapping tomography. The measurement constraints and interaction graph in this entry determine which covering problem has to be solved. The earlier measurement model is credited separately from the finite optimization here.

- Jordan Cotler, Frank Wilczek. *Quantum Overlapping Tomography*. <https://arxiv.org/abs/1908.02754>

## Source of the graph catalogue

Olivier Lalonde generated the edge-critical graphs listed in [Brendan D. McKay’s catalogue](https://users.cecs.anu.edu.au/~bdm/data/graphs.html). See also [Lalonde’s generator](https://github.com/lalondeo/gencrit) and [Gordon Royle’s order-ten data at Stony Brook](https://www3.cs.stonybrook.edu/~skiena/combinatorica/graphs/ec10.m). The external catalogues and their software retain their own terms. The release includes an independent generator, the graphs it produces and the mathematical witnesses used in the proof. The comparison uses nine graph6 tables and one order-ten table. The external files are available from their respective sources and are not bundled.

[Source locations and SHA-256 digests](code/anchor_reference_graphs.json) identify the comparison data. The [eleven-vertex isomorphism](code/graph6-witness.json) specifies the vertex map for the cited graph. The two eleven-vertex examples can be verified directly from the constructions without any external download.
