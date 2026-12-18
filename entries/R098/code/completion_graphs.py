"""Enumerate candidate bipartite graphs independently of the core argument.
Vertices in one part are sorted by degree and the other part by degree and
then by neighborhood mask. Equal-degree permutations can still give copies.
The count is a number of mask lists, not a count of isomorphism classes.
No restriction to realizable graphs is imposed beyond the stated filters."""
from pathlib import Path
import json
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from collections import Counter
def graphs(n,b):
    for a in range(1,n//2+1):
        c=n-a
        if a*c<b:continue
        # process column neighborhoods chosen from the smaller side with nondecreasing degrees
        def step(L,masks,tot,used,pairs):
            k=c-len(masks)
            if not k:
                if tot==b and used==(1<<a)-1:
                    deg=[sum((m>>j)&1 for m in masks) for j in range(a)]
                    if any(x<y for x,y in zip(deg,deg[1:])):return
                    adj=[sum(1<<(a+i) for i,m in enumerate(masks) if m>>j&1) for j in range(a)]
                    yield adj+masks
                return
            if k*L>b-tot or k*a<b-tot:return
            for d in range(L,(b-tot)//k+1):
                if d>a:break
                for mask in by[d]:
                    if masks and d==L and mask<masks[-1]:continue
                    if any((mask&m).bit_count()>2 for m in masks):continue
                    p=[t for t in by[2] if mask&t==t]
                    if any(pairs[t]>=2 for t in p):continue
                    for t in p:pairs[t]+=1
                    yield from step(d,masks+[mask],tot+d,used|mask,pairs)
                    for t in p:pairs[t]-=1
        by={i:[m for m in range(1,1<<a) if m.bit_count()==i]for i in range(1,max(a,2)+1)}
        yield from step(1,[],0,0,Counter())
def order(adj):
    n=len(adj)
    allbits=(1<<n)-1
    @lru_cache(None)
    def f(z):
        if z==allbits:return 0
        left=[]
        for k,x in enumerate(adj):
            if z>>k&1:continue
            if (z&x).bit_count()>=2:return f(z|1<<k)
            if z&x:left.append(k)
        return 1+min((f(z|1<<k) for k in left),default=99)
    return f(1)
def check():
    results=[]
    for n,b in [(7,9),(9,13),(11,16)]:
        out=Counter()
        example={}
        for g in graphs(n,b):
            assert len(g)==n and sum(v.bit_count() for v in g)==2*b
            for i,j in combinations(range(n),2):
                assert ((g[i]>>j)&1)==((g[j]>>i)&1)
                assert (g[i]&g[j]).bit_count()<=2
            t=order(g)
            out[t]+=1
            example.setdefault(t,g)
            if n==11:assert 2*t<=10
        assert dict(out)=={7:{3:1},9:{3:3,4:1},11:{4:671,5:42}}[n]
        results.append(dict(n=n,b=b,total=sum(out.values()),steps=dict(out),examples=example))
    return dict(passed=True,results=results)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    out=check()
    print(out['results'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
