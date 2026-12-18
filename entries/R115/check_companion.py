"""Reproduce the accompanying calculations in an isolated directory."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
code = Path(__file__).resolve().parent / "code"
with tempfile.TemporaryDirectory() as scratch:
    for name in ['pairing_direct.json', 'pairing_direct.py', 'pairing_exact.json', 'pairing_exact.py', 'pairing_w3.json', 'pairing_w4.json', 'pairing_w5.json', 'pairing_w6.json']:
        shutil.copyfile(code / name, Path(scratch) / name)
    for program, reference in [('pairing_exact.py', 'pairing_exact.json'), ('pairing_direct.py', 'pairing_direct.json')]:
        raw = subprocess.check_output([sys.executable, "-B", "-I", "-X", "utf8", program], cwd=scratch)
        if json.loads(raw) != json.loads((code / reference).read_bytes()):
            raise SystemExit("Mismatch in " + program)
        print(program, "passed")
