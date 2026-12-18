# Programs and data for R023

The verification commands in the [test instructions](../REPRODUCE.md) use independent temporary directories. Additional programs are supplied for inspection and may require NumPy, Node.js or PowerShell. Use a temporary copy for programs that write to their working directory. Only commands listed in the test instructions are covered by the executable checks.

- [align_matching_readouts.py](align_matching_readouts.py) — Python
- [almost_intersecting_projection.py](almost_intersecting_projection.py) — Python
- [concentrate_pauli_readouts.py](concentrate_pauli_readouts.py) — Python
- [enumerate_setting_signatures.py](enumerate_setting_signatures.py) — Python
- [pauli_concentration_checks.json](pauli_concentration_checks.json) — Data or expected output
- [pauli_concentration_example.json](pauli_concentration_example.json) — Data or expected output
- [pauli_concentration_example_result.json](pauli_concentration_example_result.json) — Data or expected output
- [pauli_hardware_capacity.py](pauli_hardware_capacity.py) — Python
- [pauli_hardware_checks.json](pauli_hardware_checks.json) — Data or expected output
- [symmetric_pauli_checks.json](symmetric_pauli_checks.json) — Data or expected output
- [symmetric_pauli_example.json](symmetric_pauli_example.json) — Data or expected output
- [symmetric_pauli_readouts.py](symmetric_pauli_readouts.py) — Python
- [ten_setting_certificates.json](ten_setting_certificates.json) — Data or expected output
- [verify_odd_graph_budget.cjs](verify_odd_graph_budget.cjs) — Node.js
- [verify_pauli_concentration.py](verify_pauli_concentration.py) — Python
- [verify_pauli_hardware.cjs](verify_pauli_hardware.cjs) — Node.js
- [verify_pauli_setting_capacity.cjs](verify_pauli_setting_capacity.cjs) — Node.js
- [verify_six_setting_matching.cjs](verify_six_setting_matching.cjs) — Node.js
- [verify_symmetric_pauli_readouts.py](verify_symmetric_pauli_readouts.py) — Python
- [verify_ten_setting_bound.py](verify_ten_setting_bound.py) — Python

The [exact almost-intersecting enumeration](almost_intersecting_exact.py) supplies the finite set-system check alongside the projection calculation.
