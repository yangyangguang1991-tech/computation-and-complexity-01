"""Two exact calculations of the principal zero-tag slice. Requires NumPy for the archived generator."""
from pathlib import Path
from itertools import combinations
import json, shutil, subprocess, sys, tempfile
code = Path(__file__).resolve().parents[1]/'code'

def multiply(x,y):
    z=0
    while y:
        if y & 1:z ^= x
        y >>= 1
        x <<= 1
        if x & 8:x ^= 11
    return z

def point(i,t,r):
    u=multiply(r,t)
    b=(t if i<4 else 0,
       (u if i in (0,3,4) else 0) ^ (t if i in (0,1,4) else 0),
       u if i in (0,2,4) else 0, u if i in (0,1,4) else 0,
       multiply(u,multiply(t,t) ^ (i in (0,4))))
    return sum(x << (3*j) for j,x in enumerate(b))

def run():
    universe=set(range(1<<15))
    transversal=set()
    pair={0}
    for r in range(1,8): # inversion permutes the seven block parameters
        totals={0}
        for i in range(5):
            group=[point(i,t,r) for t in range(1,8)]
            pair.update(x^y for x,y in combinations(group,2))
            totals={x^y for x in totals for y in group}
        transversal.update(totals)
    even={x^y for x in pair for y in pair}
    holes=sorted(universe - transversal - even)
    assert point(0,2,1)^point(0,3,1)^point(4,2,1)^point(4,3,1)==1
    assert 1 not in transversal
    assert (len(transversal),len(even),len(even-transversal))==(31805,32462,960)
    assert holes==[14173,23535,32507]
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for name in ('columns_small.py','witness_three.json'):
            shutil.copyfile(code/name,d/name)
        subprocess.run([sys.executable,'-I','-B','columns_small.py'],cwd=d,check=True,stdout=subprocess.PIPE)
        result=json.loads((d/'columns_small.json').read_bytes())
        assert result==json.loads((code/'columns_small.json').read_bytes())
        assert result['s5']['actual_transversal_covered']==len(transversal)
    return {'R112':{'transversals':len(transversal),'no_transversal':len(universe-transversal),
      'paired':len(even),'newly_covered':len(even-transversal),'covered':len(transversal|even),'missing':holes}}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(run(),indent=2))
