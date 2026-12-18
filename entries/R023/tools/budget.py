"""Check all prefixes of the exact disjoint-pair extremum on a finite grid."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
folder = Path(__file__).resolve().parents[1] / "code"
sys.path.insert(0, str(folder))
from almost_intersecting_projection import maximum_family_size
from almost_intersecting_exact import maximum_size, pair_limit

assert maximum_family_size(8, 3, 2) == 21
checked = 0
for size in range(29):
    for degree in range(1, 9):
        prefix = 0
        for budget in range(pair_limit(size, degree) + 3):
            value = maximum_size(size, degree, budget)
            if value is not None:
                prefix = max(prefix, value)
            actual = maximum_family_size(size, degree, budget)
            assert actual == prefix, (size, degree, budget, actual, prefix)
            checked += 1
assert checked == 121406
print(checked, "prefix maxima verified")
subprocess.run([sys.executable, "-B", "verify_symmetric_pauli_readouts.py"],
               cwd=folder, check=True)
