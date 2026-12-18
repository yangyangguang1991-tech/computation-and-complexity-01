from collections import Counter
import sys,json
from pathlib import Path
def all_counts(n=8):
    a=(1<<(n-2))-1
    pool=[x for x in range(1<<n) if x.bit_count()%2==0 and x.bit_count()>=4 and (x^a).bit_count()>=4]
    adj=[sum(1<<i for i,y in enumerate(pool) if (x^y).bit_count()>=4) for x in pool]
    # Static order eliminates vertices with fewer neighbors first.
    def counts(group):
        return tuple(sum((x^y).bit_count()==d for i,x in enumerate(group) for y in group[i+1:]) for d in [4,6,8])
    hits=Counter()
    examples={}
    def dfs(g,m):
        if len(g)>=12:
            key=counts(g)
            hits[key]+=1
            if key not in examples:examples[key]=g
        if len(g)+m.bit_count()<12:return
        while m:
            if len(g)+m.bit_count()<12:return
            p=m&(-m)
            m-=p
            i=p.bit_length()-1
            dfs(g+[pool[i]],m&adj[i])
    dfs([0,a],(1<<len(pool))-1)
    return hits,examples
if __name__=='__main__':
    h,e=all_counts()
    for a in sorted(h):print(a,h[a],e[a])
