"""Offline integrity checks for Computation and Complexity, Volume I, using the Python standard library."""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import os
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
IGNORE = {'.git', '.venv', '__pycache__', '.pytest_cache'}

def require(condition, message):
    if not condition:
        raise SystemExit(message)

def main():
    inventory = json.loads((ROOT / 'SHA256SUMS.json').read_bytes())
    expected = set(inventory) | {'SHA256SUMS.json'}
    paths = set()
    def collect(directory, prefix):
        with os.scandir(directory) as listing:
            for entry in listing:
                if entry.name in IGNORE:
                    continue
                name = prefix + entry.name
                require(not entry.is_symlink(), 'Unexpected symbolic link ' + name)
                if entry.is_dir(follow_symlinks=False):
                    collect(entry.path, name + '/')
                elif entry.is_file(follow_symlinks=False):
                    paths.add(name)
    collect(ROOT, '')
    require(expected == paths, 'Check missing or added files ' + repr(sorted(expected ^ paths)[:8]))
    for name, checksum in inventory.items():
        if name.startswith('entries/') and name != 'entries/R000/verify.py':
            continue
        with (ROOT / name).open('rb') as f:
            result = hashlib.file_digest(f, 'sha256').hexdigest()
        require(result == checksum, 'Checksum mismatch ' + name)
    catalog = json.loads((ROOT / 'catalog.json').read_bytes())
    ids = [row['id'] for row in catalog]
    require(ids == sorted(set(ids)) and len(ids) == 125, 'Unexpected catalog')
    for item in catalog:
        require(item['global_id'] == 'CC-01-' + item['id'], 'Wrong global identifier')
        require(item['collection'] == 'Computation and Complexity, Volume I', 'Wrong volume')
    sample = ROOT / 'entries' / ids[0] / 'verify.py'
    spec = importlib.util.spec_from_file_location('entry_verifier', sample)
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    def verify_entry(row):
        k = row['id']
        base = ROOT / 'entries' / k
        prefix = 'entries/' + k + '/'
        actual = {p[len(prefix):] for p in paths if p.startswith(prefix)}
        code = (base / 'verify.py').read_bytes()
        require(code == sample.read_bytes(), 'Different verifier ' + k)
        record = (base / 'SHA256SUMS.json').read_bytes()
        require(hashlib.sha256(record).hexdigest() == inventory[prefix + 'SHA256SUMS.json'], 'Inventory mismatch in ' + k)
        manifest = json.loads(record)
        for name, digest in manifest.items():
            require(inventory[prefix + name] == digest, 'Checksum table mismatch in ' + k)
        def get(name):
            return (base / name).read_bytes()
        require(check.inspect_record(manifest, actual, get)['id'] == k, 'Wrong identifier ' + k)
        item = json.loads(get('ENTRY.json'))
        for key in row:
            require(item[key] == row[key], 'Catalog mismatch in ' + k + ' for ' + key)
        require(item['version'] == '1.0.0', 'Wrong edition ' + k)
    require({name.split('/')[1] for name in paths if name.startswith('entries/')} == set(ids), 'Unexpected entry directory')
    with ThreadPoolExecutor(max_workers=6) as pool:
        for number, _ in enumerate(pool.map(verify_entry, catalog), 1):
            if number % 25 == 0:
                print('Checked', number, 'entries', file=sys.stderr, flush=True)
    print(json.dumps(dict(version='1.0.0', status='pass', entries=len(ids), files=len(paths)), indent=2))

if __name__ == '__main__':
    main()
