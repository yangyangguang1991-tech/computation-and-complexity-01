# Programs and data for R038

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [kernel_independent_checks.json](kernel_independent_checks.json) — Data or expected output
- [kernel_nonreversible_checks.json](kernel_nonreversible_checks.json) — Data or expected output
- [kernel_transfer_checks.json](kernel_transfer_checks.json) — Data or expected output
- [transition_kernel_checks.json](transition_kernel_checks.json) — Data or expected output
- [verify_kernel_independent.py](verify_kernel_independent.py) — Python
- [verify_kernel_nonreversible.py](verify_kernel_nonreversible.py) — Python
- [verify_kernel_transfer.cjs](verify_kernel_transfer.cjs) — Node.js
- [verify_transition_kernel.py](verify_transition_kernel.py) — Python
