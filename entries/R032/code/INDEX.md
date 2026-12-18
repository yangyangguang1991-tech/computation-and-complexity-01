# Programs and data for R032

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [critical_capacity_checks.json](critical_capacity_checks.json) — Data or expected output
- [critical_extremal_checks.json](critical_extremal_checks.json) — Data or expected output
- [verify_critical_capacity.py](verify_critical_capacity.py) — Python
- [verify_critical_extremal.cjs](verify_critical_extremal.cjs) — Node.js
