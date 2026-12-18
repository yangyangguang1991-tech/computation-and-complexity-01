# Programs and data for R004

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [cograph_checks.json](cograph_checks.json) — Data or expected output
- [finite-check.json](finite-check.json) — Data or expected output
- [p5_checks.json](p5_checks.json) — Data or expected output
- [verify_cographs.cjs](verify_cographs.cjs) — Node.js

## Exact path enumeration

Run `node verify_p5.cjs` in a working copy of this directory. The program writes [the reference results](p5_checks.json) using integer arithmetic. It enumerates the greedy orderings separately for each input. The positive-rate obstruction is proved in the paper.
