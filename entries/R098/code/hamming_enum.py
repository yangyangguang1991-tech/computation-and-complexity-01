"""Exhaust all even binary length-eight codes of size at least twelve that
contain a distance-six pair, after one translation and one coordinate permutation.
Only this normalized slice is counted. Includes explicit convex witnesses."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys,json
def dist(a,b):return (a^b).bit_count()
def histogram(code):
    assert len(set(code))==len(code) and all(0<=x<256 and x.bit_count()%2==0 for x in code)
    ds=Counter(dist(a,b) for a,b in combinations(code,2))
    assert set(ds)<=set([4,6,8])
    return tuple(ds[h] for h in [4,6,8])
def enumerate_codes():
    u=63
    pool=[x for x in range(256) if x.bit_count()%2==0 and dist(0,x)>=4 and dist(u,x)>=4]
    adj=[sum(1<<j for j,y in enumerate(pool) if dist(x,y)>=4) for x in pool]
    hits=Counter()
    examples={}
    def dfs(group,mask):
        if len(group)>=12:
            key=histogram(group)
            hits[key]+=1
            examples.setdefault(key,group)
        while mask and len(group)+mask.bit_count()>=12:
            p=mask&(-mask)
            mask-=p
            i=p.bit_length()-1
            dfs(group+[pool[i]],mask&adj[i])
    dfs([0,u],(1<<len(pool))-1)
    return hits,examples
def run():
    hits,examples=enumerate_codes()
    assert hits=={(56,8,2):180,(58,4,4):90,(59,3,4):180,(59,4,3):480,(70,4,4):60}
    # A code on eight coordinates, each coordinate labeled by a 3-bit vector.
    def check(x):
        b=0
        for i in range(8):
            if x>>i&1:b^=i
        return x.bit_count()%2==0 and b==0
    H=[x for x in range(256) if check(x)]
    assert len(H)==16 and histogram(H)==(112,0,8)
    for M in range(13,17):
        possible={histogram(A) for A in combinations(H,M)}
        assert possible=={(M*(M-1)//2-j,0,j) for j in range(M-8,M//2+1)}
    V=3
    switched=[V]+[a for a in H if dist(a,V)>=4]
    first=[a for a in H if a not in [0,15,51]]
    second=[a for a in H if a not in [0,255,15]]
    codes=[switched,first,second]
    trip=[histogram(c) for c in codes]
    assert trip==[(70,4,4),(73,0,5),(72,0,6)]
    target=(72,1,5)
    assert tuple(a+2*b+c for a,b,c in zip(*trip))==tuple(4*x for x in target)
    assert target not in hits
    return dict(passed=True,normalized_total=sum(hits.values()),anchored_pair=[0,63],
      cases=[dict(histogram=h,number=hits[h],example=examples[h]) for h in sorted(hits)],
      codes=codes,histograms=trip,numerators=[1,2,1],denominator=4,target=target)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    out=run()
    print(out['normalized_total'],out['codes'],out['histograms'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
