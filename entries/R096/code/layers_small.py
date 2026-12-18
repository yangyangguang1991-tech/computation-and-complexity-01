"""Six finite (m,N) pairs outside the 13-layer range. Reuses the obstruction
generator from the adjacent manuscript, no polynomial root search."""
import json,sys
from pathlib import Path
from math import prod,lcm
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent))
from symmetric_exclude import generate,test_vector

def jets(m,N):
    a=[F(1)]
    for h in range(1,m+1):
        v=prod(F(j*j,j*j-h*h) for j in range(m+1,N+1))
        a+=[v,v*sum(F(2*h,j*j-h*h) for j in range(m+1,N+1))]
    scale=lcm(*(x.denominator for x in a))
    return [int(scale*x) for x in a]
def check(m):
    lengths={N:jets(m,N) for N in range(m+1,17)}
    count=concavity=asym=sym=0
    cases=[]
    for A in generate(m):
        if A==tuple(range(-m,m+1,2)):continue
        count+=1
        if all(u in A and -u in A for u in [m,m-1,m-2]):
            concavity+=1
            continue
        if all(-a in A for a in A):sym+=1
        else:asym+=1
        u=test_vector(m,A)
        for N,v in lengths.items():
            if not sum(x*y for x,y in zip(u,v)):cases.append(dict(N=N,A=A))
    result=dict(m=m,N=list(lengths),matched=count,concavity=concavity,asym=asym,
                sym=sym,remaining=cases)
    print(m,count,concavity,asym,sym,'remaining',len(cases),flush=True)
    return result
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    rows=[check(m) for m in [13,14,15]]
    result=dict(passed=not any(row['remaining'] for row in rows),records=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
