"""Binary flags on a four-dimensional space. Two disjoint searches. Standard Python."""
from itertools import combinations
from pathlib import Path
from collections import Counter
import json
V=range(1,16)
holes=((1,2,4,8),(1,2,4,7),(1,2,3,4))
def dot(a,b):return (a&b).bit_count()&1
def direct(H):
    S=[v for v in V if v not in H]
    counts=[0]*(len(S)+1)
    def dfs(A):
        j=len(A)
        counts[j]+=1
        if j==len(S):return
        x=S[j]
        for a in V:
            if dot(a,x):continue
            if all(dot(a,S[i]) or dot(A[i],x) for i in range(j)):
                dfs(A+[a])
    dfs([])
    return counts
# Different approach: remove all incompatible choices when a vertex is assigned.
def search(S):
    masks=[sum(1<<y for y in V if (bin(x&y).count('1')%2)) for x in range(16)]
    def extend(remaining,taken):
        if not remaining:return taken
        x=min(remaining,key=lambda x:remaining[x].bit_count())
        a=remaining[x]
        while a:
            b=a&-a
            a-=b
            D={}
            for y,d in remaining.items():
                if y==x:continue
                if not masks[y]&b:d &= masks[x]
                if not d:break
                D[y]=d
            else:
                r=extend(D,taken+[(x,b.bit_length()-1)])
                if r is not None:return r
    return extend({x:65534^masks[x] for x in S},[])
def run():
    cases=[]
    for H in holes:
        visits=direct(H)
        assert not visits[-1]
        cases.append(dict(omitted=H,admissible_prefixes=visits))
    results=[]
    witness=None
    for n in (11,10):
        counts=Counter()
        for S in combinations(V,n):
            w=search(S)
            counts[str(w is not None)]+=1
            if w:
                assert sorted(a for a,b in w)==list(S)
                assert all(not dot(a,b) for a,b in w)
                assert all(dot(a,y) or dot(b,x) for (x,a),(y,b) in combinations(w,2))
                if not witness:witness=sorted(w)
        assert counts==({'False':1365} if n==11 else {'True':3003})
        results.append(dict(size=n,avoiding_assignment=dict(counts)))
    return dict(passed=True,representatives=cases,all_sets=results,ten=witness)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    result=run()
    print(result)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
