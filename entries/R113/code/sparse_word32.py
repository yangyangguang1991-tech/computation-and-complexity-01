"""A second check in the actual 32-bit word basis, using Gaussian integers.
No appeal to the layer-rank certificate or random-code estimates."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json
p=Path(__file__).resolve().parent
d=next(d for d in json.loads((p/'sparse_examples.json').read_text()) if d['n']==32)
if not __debug__:raise RuntimeError('assertions required')
A,B=([int(v,16) for v in d[k]] for k in ('A','B'))
assert [v%(1<<17) for v in A]==[1<<j for j in range(17)]
def apply(R,w):return sum((((x&w).bit_count())%2)<<i for i,x in enumerate(R))
def kernel(R,n):
    pivots={};null=[]
    for j in range(n):
        v=1<<j;b=apply(R,v)
        while b and b.bit_length() in pivots:
            u,w=pivots[b.bit_length()];v^=w;b^=u
        if b==0:null.append(v)
        else:pivots[b.bit_length()]=(b,v)
    return null
def generate(T):
    L=[0]
    for z in T:L+=[u^z for u in L]
    return L
common=generate(kernel(A+B,32))
old=[(u<<17)^apply(A,u<<17) for u in range(1<<15)]
assert len(set(old))==32768 and len(set(common))==4096
assert set(common)=={v for v in old if not apply(B,v)}
basis=[1<<j for j in range(32)]
# Enumerate the radius-six ball using a depth-first enumeration of positions.
seen=set();labels={}
for k in range(1,7):
    for S in combinations(basis,k):
        z=sum(S);syn=apply(A,z)
        assert syn!=0
        seen.add(syn)
holes=sorted(set(range(1,1<<17))-seen)
assert holes==d['holes']
reps=[next(w^h for w in old if apply(B,w^h)==0) for h in holes]
sign=d['phase']
V=[tuple(w^a for a in reps) for w in common]
vertices={h^z for h in holes for z in old}
byword={v:(j,b) for b,basisv in enumerate(V) for j,v in enumerate(basisv)}
assert len(vertices)==98304 and set(byword)<=vertices and len(byword)==3*4096
edges={v:[] for v in vertices}
counts=[0,0,0];sides=list(combinations(range(3),2))
for k in range(1,7):
    for S in combinations(basis,k):
        z=sum(S);r=apply(A,z)
        for m,(i,j) in enumerate(sides):
            if holes[i]^holes[j]!=r:continue
            counts[m]+=1
            for w in V:
                x,y=w[i]^z,w[j]^z
                # Projection of one translated basis vector onto all candidate words.
                assert x in vertices and y in vertices
                assert (x in byword)==(y in byword)
                if x in byword:
                    a,b=byword[x];f,g=byword[y]
                    assert b==g and (sign[i]-sign[a]-sign[j]+sign[f])%4==2
                # Equations for a row annihilating every such column.
                diff=(2+sign[i]-sign[j])%4
                edges[x].append((y,diff))
                edges[y].append((x,(-diff)%4))
assert counts==[12,8,9]
coef={};owner={};free=set();sizes=Counter()
for root in sorted(vertices):
    if root in coef:continue
    q=[root];coef[root]=0;consistent=True
    for x in q:
        owner[x]=root
        for y,j in edges[x]:
            v=(j+coef[x])%4
            if y in coef:
                if coef[y]!=v:consistent=False
            else:q.append(y);coef[y]=v
    if consistent:free.add(root)
    sizes[len(q),consistent]+=1
before=len(free)
# Orthogonality to each added basis vector kills any remaining scalar.
for w in V:
    parts={owner[x] for x in w if owner[x] in free}
    assert len(parts)<=1
    if parts:
        r=next(iter(parts))
        c=Counter((sign[i]+coef[x])%4 for i,x in enumerate(w) if owner[x]==r)
        if (c[0]-c[2],c[1]-c[3])!=(0,0):free.remove(r)
assert not free
assert (13*len(old)+89)//90==4734
report=dict(original_words=len(old),new_vectors=len(V),result_dimension=len(old)+len(V),holes=holes,
    candidate_coordinates=len(vertices),pair_counts=counts,columns_from_errors=sum(counts)*len(V),
    components=[(k,ok,t) for (k,ok),t in sorted(sizes.items())],free_before=before,free_after=len(free))
print(report)
(p/'sparse_word32.json').write_text(json.dumps(report,indent=2)+'\n',encoding='ascii')
