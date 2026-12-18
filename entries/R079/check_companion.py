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
    for name in ['catalog_quantum.json', 'verify_catalog_quantum.py']:
        shutil.copyfile(code / name, Path(scratch) / name)
    for program, reference in [('verify_catalog_quantum.py', 'catalog_quantum.json')]:
        raw = subprocess.check_output([sys.executable, "-B", "-I", "-X", "utf8", program], cwd=scratch)
        if json.loads(raw) != json.loads((code / reference).read_bytes()):
            raise SystemExit("Mismatch in " + program)
        print(program, "passed")
