# Programs and data for R005

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [audit_clifford4_bfs.cjs](audit_clifford4_bfs.cjs) — Node.js
- [audit_clifford4_classes.cjs](audit_clifford4_classes.cjs) — Node.js
- [classify_clifford4_maxima.cjs](classify_clifford4_maxima.cjs) — Node.js
- [clifford4_bfs_all.json](clifford4_bfs_all.json) — Data or expected output
- [clifford4_bfs_chain.json](clifford4_bfs_chain.json) — Data or expected output
- [clifford4_classes_independent_audit.json](clifford4_classes_independent_audit.json) — Data or expected output
- [clifford4_frames_search.json](clifford4_frames_search.json) — Data or expected output
- [clifford4_independent_audit.json](clifford4_independent_audit.json) — Data or expected output
- [clifford4_maxima_classification.json](clifford4_maxima_classification.json) — Data or expected output
- [clifford4_search_results.json](clifford4_search_results.json) — Data or expected output
- [clifford5_chain_family_search_results.json](clifford5_chain_family_search_results.json) — Data or expected output
- [clifford_bfs_independent.json](clifford_bfs_independent.json) — Data or expected output
- [clifford_chain_family_certificate.json](clifford_chain_family_certificate.json) — Data or expected output
- [clifford_cnot_certificate.json](clifford_cnot_certificate.json) — Data or expected output
- [pauli_spreading_chain_certificate.json](pauli_spreading_chain_certificate.json) — Data or expected output
- [prior_database_comparison.json](prior_database_comparison.json) — Data or expected output
- [verify_clifford4_bfs.cjs](verify_clifford4_bfs.cjs) — Node.js
- [verify_clifford_chain_family.cjs](verify_clifford_chain_family.cjs) — Node.js
- [verify_clifford_cnot.cjs](verify_clifford_cnot.cjs) — Node.js
- [verify_pauli_spreading_chain.cjs](verify_pauli_spreading_chain.cjs) — Node.js

[Four-site enumeration](four-site.cjs) reconstructs both distance distributions and the two maximizing orbits. Run it with Node.js from the code directory.

