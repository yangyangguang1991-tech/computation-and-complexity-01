"""Independent set-based checks and exhaustive small binary extremal examples."""
import json
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb
from pathlib import Path
def words(G,n):
    seen={(0,)*n}
    for row in G:
        assert len(row)==n and all(t in range(3) for t in row)
        seen={tuple((x+h*y)%3 for x,y in zip(r,row)) for h in range(3) for r in seen}
    return {''.join('XYZ'[x] for x in v) for v in seen}

def audit(row,single):
    n,w=row['n'],row['w']
    if single:
        m=row['m']
        G=row['G']
        assert len(G)==m and all(r[:m]==[int(j==i) for j in range(m)] for i,r in enumerate(G))
        # Count via dual words with a forced suffix, independent of the primal ranks.
        hist=[0]*(n+1)
        for u in product(range(3),repeat=n-m):
            p=[-sum(x*y for x,y in zip(r[m:],u))%3 for r in G]
            v=p+list(u)
            hist[sum(x!=0 for x in v)]+=1
        assert hist[0]==1
        for j,layer in enumerate(row['layers']):
            Z=sum(hist[i]*comb(n-i,j-i) for i in range(1,j+1))
            assert layer['j']==j and layer['N']==comb(n,j)
            assert Q(Z,2*comb(n,j))==Q(layer['P'])<=Q(row['bad_bound'])
        if m>8:return (0,0,1)
        table=words(G,n)
        assert len(table)==3**m
    else:
        assert all(len(G)==w for G in row['blocks'])
        table=set().union(*(words(G,n) for G in row['blocks']))
        assert sorted(table)==row['settings']
        assert len(table)<=row['budget']==3**w*len(row['blocks'])
    count=errors=0
    for j in range(w+1):
        count+=comb(n,j)
        missing=bad=0
        for S in combinations(range(n),j):
            nproj=len({tuple(a[i] for i in S) for a in table})
            missing+=3**j-nproj
            bad+=nproj<3**j
        if single:
            assert Q(missing,comb(n,j)*3**j)==Q(row['layers'][j]['miss'])
            assert bad==row['layers'][j]['bad']
        else:
            assert row['j_bad_missing'][j]==[j,bad,missing] and bad<=comb(n,j)*Q(row['delta'])
        errors+=missing
    return (count,errors,int(single))

def exact(n):
    pairs=list(combinations(range(n),2))
    best=ties=trials=0
    for A in combinations(range(2**n),4):
        hits=sum(len({((x>>i)&1,(x>>j)&1) for x in A}) for i,j in pairs)
        trials+=1
        if hits>best: best=hits;ties=1
        elif hits==best: ties+=1
    bound=1-Q(n-3,6*(n-1))
    optimum=Q(best,len(pairs)*4)
    assert optimum<=bound and (optimum==bound)==(n%3==0)
    return [n,trials,ties,str(optimum),str(bound)]

if __name__=='__main__':
    assert __debug__
    data=json.loads(Path(__file__).with_name('coverage_design.json').read_bytes())
    checks=[audit(r,key=='single') for key in ('single','multi') for r in data[key]]
    print(json.dumps(dict(totals=list(map(sum,zip(*checks))),binary=[exact(n) for n in range(3,7)]),indent=2))
