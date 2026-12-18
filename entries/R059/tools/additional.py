"""Replay the supplementary certificates on the temporary copy made by compute.py."""
import json
import sys
from pathlib import Path
import subprocess
import shutil
from hashlib import sha256

if not __debug__:
    raise SystemExit("Assertions are required.")
root=Path(__file__).resolve().parents[1]
folder=root/'code'
def read(name):
    return json.loads((folder/name).read_bytes())
for script in ['verify_public_e27.py', 'verify_catalog_five.py']:
    if script.endswith('.cjs'):
        executable=shutil.which("node")
        if not executable:raise RuntimeError("Install Node.js to run "+script)
        cmd=[executable,script]
    else:
        cmd=[sys.executable,'-B','-X','utf8',script]
    before=read(Path(script).with_suffix('.json')) if script in ('distance_audit.py','witness_moments.py') else None
    raw=subprocess.run(cmd,cwd=folder,stdout=subprocess.PIPE,check=True).stdout
    if before is not None:
        assert read(Path(script).with_suffix('.json'))==before
    if script=='verify_binary_slice.cjs':assert json.loads(raw)==read('binary_slice.json')
    if script=='verify_public_e27.py':
        assert json.loads(raw)==read('public_e27.json')
        assert json.loads(raw)['integer_comparisons']==1634462
        assert (folder/'e27_57cert.json.gz').read_bytes()==(folder/'public_e27_dual.json.gz').read_bytes()
    if script=='verify_catalog_five.py':
        assert json.loads(raw)==read('catalog_five.json')
        assert json.loads(raw)['integer_equalities']==112959
    if script=='pe_four_orbit_check.py':
        o=json.loads(raw)
        assert [o['transformed_rows'],o['affine_tests'],o['strict_comparisons']]==[616,4224,39904]
        assert o['note_sha256']==sha256((folder/'pe_four_closure_note.md').read_bytes()).hexdigest()
    if script=='verify_almost_intersecting_exact.py':
        out=json.loads(raw)
        assert out['status']=='PASS' and len(out['graphCases'])==33
        assert (out['witnessFamilies'],out['directShadowValues'])==(262,43980)
    if script=='verify_amplitude_damping.cjs':assert json.loads(raw)['status']=='PASS'
    print(script,'passed')
