"""Run the four scripts in an empty folder, then compare their JSON data and check the matrix digest."""
from pathlib import Path
from hashlib import sha256
import tempfile,sys,shutil,subprocess,json
here=Path(__file__).resolve().parent
inputs=[]
scripts=['gap_bounds.py','gap_templates.py','gap_matrix.py','gap_audit.py']
reports=[f[:-3]+'.json' for f in scripts]
def digest(path):return sha256(path.read_bytes()).hexdigest()
def replay(base):
    if not __debug__:raise SystemExit('enable assertions')
    with tempfile.TemporaryDirectory(dir=base,prefix='matrix_') as temp:
        d=Path(temp)
        for name in scripts+inputs:shutil.copyfile(base/name,d/name)
        for name in scripts:
            cmd=[sys.executable,'-B','-I','-X','utf8',name]
            subprocess.run(cmd,cwd=d,check=True,stdout=subprocess.DEVNULL)
            print('passed',name,flush=True)
        for name in reports:
            x,y=(json.loads(p.read_text(encoding='utf8')) for p in (base/name,d/name))
            if name=='gap_audit.json':
                assert y.pop('matrix_sha256')==digest(d/'gap_matrix.json')
                # Machine outputs may end in either LF or CRLF.
                buf=(base/'gap_matrix.json').read_bytes().rstrip(b'\r\n')
                assert x.pop('matrix_sha256') in {sha256(buf+end).hexdigest() for end in (b'',b'\n',b'\r\n')}
            assert x==y, name
        return {f:digest(d/f) for f in inputs+scripts+reports}
if __name__=='__main__':
    data=replay(here)
    if 'record' in sys.argv:
        (here/'gap_replayed.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    print('Identical outputs:',len(reports))
