"""Run this entry’s designated mathematical checks on temporary copies."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import tempfile
import shutil
import os

root = Path(__file__).resolve().parent
record = json.loads((root / 'ENTRY.json').read_bytes())
if not __debug__:
    raise RuntimeError('Enable Python assertions for these checks.')
def main():
    if not record['test_files']:
        print('No automated mathematical test is designated for this entry.')
    for item in record['test_files']:
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            for d in ('tools','code'):
                if (root/d).exists():
                    shutil.copytree(root/d,work/d)
            shutil.copyfile(root/'ENTRY.json',work/'ENTRY.json')
            target=work/'papers'/'0002'
            target.mkdir(parents=True)
            shutil.copyfile(root/'papers/0002/main.pdf',target/'main.pdf')
            p = subprocess.run([sys.executable,'-I','-B','-X','utf8',item],cwd=work,
                               capture_output=True,env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'})
            if p.returncode:
                sys.stderr.buffer.write(p.stderr)
                raise SystemExit(item+' failed')
            answers = {'tools/star.py':'star-bounds.json', 'tools/seven.py':'seven-check.json',
                       'tools/matrix.py':'matrix-check.json', 'tools/finite.py':'finite-check.json'}
            if item in answers:
                if json.loads(p.stdout) != json.loads((root/'code'/answers[item]).read_bytes()):
                    raise SystemExit('Unexpected result for '+item)
            print(record['id'], item, 'passed', flush=True)

if __name__ == '__main__':
    main()
