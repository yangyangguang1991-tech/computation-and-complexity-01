# Programs and data for R022

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [integer_shadow_checks.json](integer_shadow_checks.json) — Data or expected output
- [irrational_threshold_checks.json](irrational_threshold_checks.json) — Data or expected output
- [verify_integer_shadow_curve.cjs](verify_integer_shadow_curve.cjs) — Node.js
- [verify_irrational_threshold.cjs](verify_irrational_threshold.cjs) — Node.js
