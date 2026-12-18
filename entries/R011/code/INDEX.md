# Programs and data for R011

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [compile_four_t.cjs](compile_four_t.cjs) — Node.js
- [four_t_100_qubit_input.json](four_t_100_qubit_input.json) — Data or expected output
- [four_t_100_qubit_mixture.json](four_t_100_qubit_mixture.json) — Data or expected output
- [four_t_compiler_checks.json](four_t_compiler_checks.json) — Data or expected output
- [four_t_exact_certificate.json](four_t_exact_certificate.json) — Data or expected output
- [t_count_boundary_checks.json](t_count_boundary_checks.json) — Data or expected output
- [verify_four_t_compiler.cjs](verify_four_t_compiler.cjs) — Node.js
- [verify_t_count_boundary.cjs](verify_t_count_boundary.cjs) — Node.js
