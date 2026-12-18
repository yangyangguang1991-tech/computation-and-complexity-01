# CC-01-R072 · References and comparisons

[Entry](README.md) · [Evidence](EVIDENCE.md)

Evaluate the aggregate resource sum for a homogeneous list. Check the convention for squared Bures distance separately in the high-confidence estimate.

1. Kenny Chen, Mina Doosti, Ryan Sweke, Chirag Wadhwa. *Distributed Quantum Property Testing with Quantum Carrier Pigeons*. <https://arxiv.org/abs/2609.08864>
2. Mina Doosti, Ryan Sweke, Chirag Wadhwa. *Distributed Quantum Property Testing with Communication Constraints*. <https://arxiv.org/abs/2604.05962>
3. Angelos Pelecanos, Jack Spilecki, Ewin Tang, John Wright. *Mixed state tomography reduces to pure state tomography*. <https://arxiv.org/abs/2511.15806>
4. Zhenyuan Huang, Kun Wang and Ping Xu. *Worst-Case Sample Complexity Bounds for Distributed Inner Product Estimation with Local Randomized Measurements*. <https://arxiv.org/abs/2605.14256> Compare their Hamming-distance kernels under local measurement constraints.
5. Marcel Hinsche et al.. *Efficient distributed inner product estimation via Pauli sampling*. <https://arxiv.org/abs/2405.06544> This protocol uses Pauli sampling for cross-platform verification. The present model specifies communication resources separately.

A citation identifies a source, a comparison or a question. The inclusion of a statement in this collection does not establish its priority. Consult the version cited in each proof for the precise hypotheses. External works retain their original terms.

## Articles in this collection

- [CC-01-R069 · Certification, equality and tomography with hybrid messages](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R069)
- [CC-01-R079 · Equality testing with two homogeneous budgets](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R079)
- [CC-01-R081 · Equality testing for two heterogeneous budget lists](https://github.com/yangyangguang1991-tech/computation-and-complexity-01/tree/v1.0.0/entries/R081)

## Attribution and scope

Anshu, Landau and Liu study distributed quantum inner product estimation. Arunachalam and Schatzki treat limited quantum communication. Specify the public randomness, copy budgets, communication and available entanglement before comparing sample bounds.

- Anurag Anshu, Zeph Landau, Yunchao Liu. *Distributed quantum inner product estimation*. <https://arxiv.org/abs/2111.03273>

- Srinivasan Arunachalam, Louis Schatzki. *Distributed inner product estimation with limited quantum communication*. <https://arxiv.org/abs/2410.12684>

## Channel assumptions in state certification

Kenny Chen, [Distributed Property Testing with (Quantum) Carrier Pigeons. Tight Bounds on State Certification](https://arxiv.org/abs/2606.31753), proves unconditional lower bounds and a matching public-coin upper bound. The [joint manuscript by Chen, Doosti, Sweke and Wadhwa](https://arxiv.org/abs/2609.08864) treats both public and private randomness.
