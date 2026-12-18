"""Separate rank audit. The only shared input is the certificate codimension_defect.json.
Do not call any construction routines. Work over integers and the field of order 3.
"""
from pathlib import Path
from itertools import combinations, product
from collections import Counter
import json

def verify(B,n=16):
    # Degree 0 and 1 and 2 on physical bits. Use products including identity.
    assert len(set(B))==len(B)
    assert all(0<=z<1<<n and z%2==0 for z in B)
    rows=[[1]*len(B)]
    for i,j in combinations(range(n),2):
        row=[1 if (s>>i)%2==(s>>j)%2 else -1 for s in B]
        assert sum(row)==0
        rows.append(row)
    pivots={}
    for row in rows:
        a=[x%3 for x in row]
        for k,x in enumerate(a):
            if not x:continue
            if k not in pivots:
                pivots[k]=[(z*x)%3 for z in a]
                break
            q=pivots[k]
            for i in range(k,len(a)):a[i]=(a[i]-x*q[i])%3
    assert len(pivots)==len(B)
    return len(pivots)

def run():
    cert=json.loads(Path(__file__).with_name('codimension_defect.json').read_text(encoding='utf8'))
    seed=cert['frames']+[cert['T']]
    ranks=[verify(b) for b in seed]
    assert ranks==[16,16,16,32]
    # Canonical representatives zero on unit inputs. Precomputed masks for
    # x_0,x_1,x_2,x_3 in lexicographic order, little-endian truth tables.
    generators=[0xaaaa,0xcccc,0xf0f0,0xff00]
    def normal(x):
        for i,p in enumerate(generators):
            if x & (1<<(1<<i)):x^=p
        return x
    used=sum(seed,[])
    assert len(set(used))==len(used)==80
    five=Counter(normal(x) for x in used)
    assert sorted(five.values())==[16]*5
    rest={}
    for x in range(0,2**16,2):
        k=normal(x)
        if k not in five:rest.setdefault(k,[]).append(x)
    # Translate each remaining block to the same size-16 frame.
    prototype=sorted(z^next(iter(rest)) for z in next(iter(rest.values())))
    assert len(rest)==2043 and verify(prototype)==16
    for k,b in rest.items():assert sorted(z^k for z in b)==prototype
    assert sum(ranks)+16*len(rest)==32768
    # Check all four high-interval templates directly on the sign matrices.
    d=[13,3,7,11,15,15,15,15]
    cells=[]
    for y in range(16):
        b=[]
        for x in range(8):
            mask=0
            for a in range(8):
                bit=(a&x).bit_count()%2
                mask|=bit<<a
                mask|=(bit^((d[a]&y).bit_count()%2))<<(8+a)
            b.append(mask)
        cells.append(b)
    assert len(set(sum(cells,[])))==128
    parts=[
      [[i,i+1] for i in range(0,16,2)],
      [[0,2,4,6],[1,3,5,7],[8,9],[10,11],[12,13],[14,15]],
      [[0,2,4,6],[1,3,9,11],[5,7,8,10],[12,13],[14,15]],
      [[0,2,4,6],[1,3,5,7],[8,10,12,14],[9,11,13,15]]]
    checks=[]
    for T in parts:
        assert sorted(sum(T,[]))==list(range(16))
        sizes=[verify(sum((cells[i] for i in part),[])) for part in T]
        assert sum(sizes)==128
        checks.append(sizes)
    axes=[]
    for a,b in product(range(8),repeat=2):
        cols=[(i,0) for i in range(8)]+[(0,j) for j in range(1,8)]+[(1,1)]
        axes.append(sum(((((a&i).bit_count()+(b&j).bit_count())%2)<<k)
            for k,(i,j) in enumerate(cols)))
    assert verify(axes)==64
    return dict(passed=True,field=3,seed_ranks=ranks,other_frames=len(rest),
        total_rank=sum(ranks)+16*len(rest),normalized_tags=sorted(five),
        interval_ranks=checks,axis_rank=len(axes))
if __name__=='__main__':
    if not __debug__:raise SystemExit('run without -O')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
