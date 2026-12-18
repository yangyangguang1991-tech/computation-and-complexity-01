"""Fully exhaustive five-position seed and exact distance/radius profiles.
No code shared with either direction checker. Python 3.10+, NumPy."""
from pathlib import Path
from math import comb
import json
from itertools import combinations
import numpy as np
from collections import Counter
home=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('enable assertions')
pows=[1,2,4,3,6,7,5]
def mul(a,b):return pows[(pows.index(a)+pows.index(b))%7] if a*b else 0
def count5():
    vals=np.zeros(8**5,np.int16)
    kept=vals.copy()
    columns=[]
    tag_number=0
    for ell in range(1,8):
        inv=next(a for a in range(1,8) if mul(a,ell)==1)
        sets=[]
        for i in range(5):
            X=[]
            for t in range(8):
                a=t if i!=4 else 0
                b=mul(t,inv)
                x=(b if i in [0,3,4] else 0)^(t if i in [0,1,4] else 0)
                y=b if i in [0,2,4] else 0
                z=b if i in [0,1,4] else 0
                h=mul(inv,mul(t,mul(t,t))^(t if i in [0,4] else 0))
                label=a+8*x+64*y+512*z+4096*h
                X.append(label)
                tag=(1<<i if i<4 else 15)<<tag_number
                if t:columns.append(label+(tag<<15))
            sets.append(X)
        for start,dist in [(0,vals),(1,kept)]:
            v=np.array([0])
            for X in sets:
                v=(v[:,None]^np.array(X[start:])[None,:]).ravel()
            np.add.at(dist,v,1)
        tag_number+=4
    assert len(columns)==245 and all(columns)
    # Zero sums of length at most 4 are ruled out by injective pair sums
    # on the columns together with zero. Length 5 requires one of each.
    pairs=[a^b for a,b in combinations(columns+[0],2)]
    assert len(pairs)==len(set(pairs)) and 0 not in pairs
    assert vals[0]==7 and kept[0]==0
    assert (vals>0).all()
    return dict(total_columns=len(columns),tested_pair_sums=len(pairs),
        formal_tuples=7*8**5,kept_tuples=7**6,target_size=len(vals),formal_covered=int(np.count_nonzero(vals)),
        actual_transversal_covered=int(np.count_nonzero(kept)),zeros_after_deletion=int(kept[0]),
        formal_counts=dict(sorted(Counter(map(int,vals)).items())),unrepresented_by_transversals=int(np.count_nonzero(kept==0)))
def profile(c,r):
    # Before consuming a column d[u] is the shortest subset of previous
    # columns reaching u. A nonempty zero relation has a unique last index.
    N=1<<r
    z=np.arange(N,dtype=np.int32)
    d=np.full(N,100,np.int16)
    d[0]=0;mind=100
    for x in c:
        assert 0<x<N
        mind=min(mind,int(d[x])+1)
        d=np.minimum(d,1+d[z^x])
    assert int(d.max())<100
    return dict(n=len(c),rank=r,k=len(c)-r,d=mind,radius=int(d.max()),
                first_farthest=int(d.argmax()),profile=np.bincount(d).tolist())
B=json.loads((home/'witness_three.json').read_text())['examples'][0]
C=[a for a,b in B['columns']]
assert len(C)==45
ext=[x+(1<<19) for x in C+[0]]
a=profile(C,19);b=profile(ext,20)
assert (a['d'],a['radius'],b['d'],b['radius'])==(7,6,8,7)
assert b['profile']==[x+y for x,y in zip(a['profile']+[0],[0]+a['profile'])]
out=dict(s5=count5(),r93=a,extended=b,extended_columns=ext)
print(out['s5'],a,b)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
