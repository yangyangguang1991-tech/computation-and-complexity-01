"""Run all four domination verifiers in a separate temporary tree and compare their output files."""
from pathlib import Path
import shutil,hashlib,json,sys,subprocess,tempfile
w=Path(__file__).resolve().parent
records={}
with tempfile.TemporaryDirectory() as t:
    for k in ('witness','tests','cross','lines'):
        name='domination_'+k
        p=Path(t)/(name+'.py')
        shutil.copyfile(w/p.name,p)
        subprocess.run([sys.executable,'-I','-B','-X','utf8',str(p)],cwd=t,check=True)
        f=p.with_suffix('.json')
        if f.read_text(encoding='utf8')!=(w/f.name).read_text(encoding='utf8'):raise ValueError(f.name)
        records[f.name]={'verified':True,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
print('4/4 results match after newline normalization')
