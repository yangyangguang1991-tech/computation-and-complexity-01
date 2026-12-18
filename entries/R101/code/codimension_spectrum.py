"""Exact finite tests for the spectrum constructions, independent of floating point."""
from itertools import product
from pathlib import Path
import json

def check_family(t):
    m=1<<(t-1)
    n=2*m
    patterns=[13,3,7,11]+[15]*(m-4)
    def image(y):
        return sum(((y&d).bit_count()%2)<<a for a,d in enumerate(patterns))
    assert len({image(y) for y in range(16)})==16
    e,u,v,w=1,2,4,8
    P=[(u,v),(u,w),(u,e^v^w)]
    def flat(base,directions):
        points=[base]
        for p in directions:points+=[q^p for q in points]
        return sorted(points)
    def block(directions):
        # Nonconstant restricted moments plus 1 evaluated on all x and the flat.
        labels={a+m*sum((((d&b).bit_count()%2)*bit)<<j for j,b in enumerate(directions))
            for a,d in enumerate(patterns) for bit in (0,1)}
        assert len(labels)==n
        sums={x^y for x in labels for y in labels}
        assert sums==set(range(m<<len(directions)))
        return len(sums)
    for i in range(3):assert block(P[i])==2*n
    assert block((e,))==n
    templates=[
        [(a,(e,)) for a in range(0,16,2)],
        [(0,P[0]),(e,P[0])]+[(a,(e,)) for a in range(8,16,2)],
        [(0,P[0]),(e,P[1]),(e^v,P[2]),(v^w,(e,)),(u^v^w,(e,))],
        [(a,P[0]) for a in [0,e,w,e^w]]]
    for template in templates:
        assert sorted(y for a,b in template for y in flat(a,b))==list(range(16))
    losses=[8-len(T) for T in templates]
    assert losses==[0,2,3,4]
    # Smaller example, two axes plus a nonaxial point.
    cols=set(range(m))|{x*m for x in range(m)}|{m+1}
    assert len(cols)==n and {x^y for x in cols for y in cols}==set(range(m*m))
    return dict(t=t,n=n,omega=8*n,local_deficits=losses,axis_block=m*m,
        character_ranks=[n,2*n,2*n,2*n])
def lift(t):
    # Recreate the five cosets from functions on a larger binary vector space.
    n=1<<t
    c=[sum((((a&x).bit_count()&1)<<x) for x in range(n)) for a in range(n)]
    g=c[1]&c[4]
    bases=[c[1]&c[2],g,0,g^(c[4]&c[10]),c[1]&c[8]]
    L2={0,4,10,14}
    L3={0,1,8,9}
    old={tag^ch for tag in bases for ch in c}
    assert len(old)==5*n
    buckets=[[] for _ in range(4)]
    for a in range(n):
        k=a%16
        tags=bases[:]
        if k in L2:tags[1],tags[3]=tags[3],tags[1]
        if k in L3:tags[2],tags[4]=tags[4],tags[2]
        j=0 if k<4 else (1 if k in {8,9,12,13} else 2)
        for i,tag in enumerate(tags):
            buckets[(0 if i==j else 3) if i<3 else i-2].append(tag^c[a])
    assert [len(B) for B in buckets]==[n,n,n,2*n] and set(sum(buckets,[]))==old
    for B in buckets[:3]:
        assert all((s^r).bit_count()==n//2 for s in B for r in B if s!=r)
    T=buckets[3]
    from itertools import combinations
    adj={s:set() for s in T}
    for s,r in combinations(T,2):
        if (s^r).bit_count()!=n//2:adj[s].add(r);adj[r].add(s)
    # Distinct high-bit characters must give independent components of size 32.
    seen=set()
    comps=[]
    for s in T:
        if s in seen:continue
        todo=[s]
        seen.add(s)
        odd=False
        for r in todo:
            for u in adj[r]:
                if adj[r]&adj[u]:odd=True
                if u not in seen:seen.add(u);todo.append(u)
        assert odd and len(todo)==32
        comps.append(len(todo))
    assert len(comps)==n//16
    return dict(n=n,labels_changed=len(old),odd_components=len(comps),component_size=32)
def run():
    achievable={0}
    for i in range(1,257):
        achievable={a+b for a in achievable for b in (0,2,3,4)}
        assert achievable==set(range(4*i+1))-{1}
    return dict(passed=True,characters=[check_family(t) for t in range(4,11)],
        lifts=[lift(t) for t in range(4,10)],checked_coset_counts=i,
        interval_15_qubits=[2048-max(achievable),2048],exception_handled_by_switch=2047)
if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
