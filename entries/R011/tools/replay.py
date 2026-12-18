"""Recreate reviewed fixtures in empty directories. Never writes to the checkout."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / 'code'
# Each line gives program, expected JSON, additional local files and any arguments.
TESTS = {'R011': [('verify_t_count_boundary.cjs', 't_count_boundary_checks.json', 'four_t_exact_certificate.json', ''), ('compile_four_t.cjs', 'four_t_100_qubit_mixture.json', 'verify_t_count_boundary.cjs four_t_exact_certificate.json four_t_100_qubit_input.json', 'four_t_100_qubit_input.json four_t_100_qubit_mixture.json'), ('verify_four_t_compiler.cjs', 'four_t_compiler_checks.json', 'compile_four_t.cjs verify_t_count_boundary.cjs four_t_exact_certificate.json four_t_100_qubit_input.json', '')]}

def run(key, case):
    source, expected, deps, args = case
    tool = shutil.which('node') if source.endswith('.cjs') else sys.executable
    if not tool:
        raise RuntimeError('Install Node.js or choose a Python-only group.')
    with tempfile.TemporaryDirectory(prefix='qc-replay-') as td:
        work = Path(td)
        for dep in [source, *deps.split()]:
            shutil.copyfile(ARCHIVE / dep, work / dep)
        if (work / expected).exists():
            raise ValueError('The output must be absent on entry')
        cmd = [tool] + ([] if source.endswith('.cjs') else ['-B', '-X', 'utf8']) + [source] + args.split()
        env = dict(os.environ)
        for name in ('PYTHONOPTIMIZE','PYTHONPATH','NODE_OPTIONS'):
            env.pop(name, None)
        proc = subprocess.run(cmd, cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.returncode:
            raise RuntimeError(source + '\n' + proc.stderr.decode('utf8','replace')[-1400:])
        output = work / expected
        raw = output.read_bytes() if output.exists() else proc.stdout
        value = json.loads(raw)
        reference = json.loads((ARCHIVE / expected).read_bytes())
        mode = 'equal JSON values'
        if source == 'verify_four_t_compiler.cjs':
            for data in (value, reference):
                elapsed = data.pop('elapsedMilliseconds')
                if type(elapsed) not in (int,float) or not elapsed >= 0:
                    raise ValueError('Invalid runtime value')
            mode += ' except elapsedMilliseconds'
        if value != reference:
            keys = [k for k in reference if value.get(k) != reference[k]] if isinstance(value,dict) else []
            raise ValueError(f'{source} differs from {expected} {keys}')
        return dict(entry=key, program=source, inputs=deps.split(), arguments=args.split(), result=expected,
                    reference_sha256=hashlib.sha256((ARCHIVE / expected).read_bytes()).hexdigest(), comparison=mode)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('entries', nargs='*', help='IDs to recompute, or omit for all.')
    options = parser.parse_args()
    for name in options.entries or TESTS:
        if name not in TESTS:
            parser.error('Supported IDs are ' + ', '.join(TESTS))
        for test in TESTS[name]:
            print(json.dumps(run(name, test), sort_keys=True), flush=True)
