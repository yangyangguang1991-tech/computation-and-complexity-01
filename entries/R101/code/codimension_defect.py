"""Small auditable counterexample to completion at a one-dimensional deficit.
Rows are 16-bit sign masks with bit 0 zero. Bit i equals one for sign -1.
Dividing each mask by two yields the 15-qubit Fourier label.
No numerical linear algebra or external packages are needed."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json

def char(a,t=4):
    return sum(((a&x).bit_count()&1)<<x for x in range(1<<t))

def dot(a,b,n=16):
    return n-2*(a^b).bit_count()

def seed():
    W=list(map(char,range(16)))
    g1=W[1]&W[2]
    g2=W[1]&W[4]
    h2=W[4]&W[10]
    h3=W[1]&W[8]
    A={0,1,2,3}
    B={8,9,12,13}
    C=set(range(16))-A-B
    tags=(g1,g2,0,g2^h2,h3)
    base=[[x^z for x in W] for z in tags]
    changed=[b[:] for b in base]
    for a,b,plane in [(1,3,[0,4,10,14]),(2,4,[0,1,8,9])]:
        for i in plane:changed[a][i],changed[b][i]=changed[b][i],changed[a][i]
    selected=[changed[j][i] for j,S in enumerate((A,B,C))for i in sorted(S)]
    T=[changed[j][i] for j,S in enumerate((A,B,C))for i in sorted(set(range(16))-S)]
    triple=[changed[0][8],changed[1][0],changed[2][8]]
    return W,base,changed,[selected,changed[3],changed[4]],T,triple

def gram(rows,n):
    for j in range(n):
        for i in range(j):
            assert sum(((x>>i)^(x>>j))&1 for x in rows)*2==len(rows)

def components(rows,n):
    colors={}
    out=[]
    for start in rows:
        if start in colors:continue
        colors[start]=1
        q=[start]
        good=True
        for a in q:
            for b in rows:
                if b==a or dot(a,b,n)==0:continue
                if b not in colors:
                    colors[b]=-colors[a];q.append(b)
                elif colors[b]==colors[a]:good=False
        out.append([len(q),good])
    return out

def partition15():
    W,base,changed,special,T,triple=seed()
    used=set().union(*map(set,base))
    for i in range(0,65536,2):
        if i in used:continue
        coset=[i^x for x in W]
        assert used.isdisjoint(coset)
        used.update(coset)
        yield coset
    assert len(used)==32768
    yield from special
    yield T

def run():
    W,base,changed,special,T,triple=seed()
    assert len({x for b in base for x in b})==80
    assert sorted(sum(base,[]))==sorted(sum(changed,[]))==sorted(sum(special,[])+T)
    for rows in base+changed+special:
        assert len(rows)==16 and all(dot(x,y)==0 for x,y in combinations(rows,2))
    assert triple==[30600,36960,21760] and set(triple)<=set(T)
    dots=[dot(x,y) for x,y in combinations(triple,2)]
    assert dots==[-4,8,4]
    groups=components(T,16)
    assert groups==[[32,False]]
    seen=set()
    counts=Counter()
    for block in partition15():
        assert seen.isdisjoint(block)
        seen.update(block)
        counts[len(block)]+=1
        gram(block,16)
    assert seen==set(range(0,65536,2)) and counts=={16:2046,32:1}
    edges=sum(dot(x,y)!=0 for x,y in combinations(T,2))
    return dict(passed=True,physical_qubits=15,labels=len(seen),dimension=sum(counts.values()),
        uniform_supports={str(k):v for k,v in counts.items()},off_diagonal_tests=sum(counts.values())*120,
        triangle=triple,triangle_inner_products=dots,T=T,frames=special,components=groups,edges=edges)
if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    obj=run()
    print({k:v for k,v in obj.items() if k not in ('frames','T')})
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
