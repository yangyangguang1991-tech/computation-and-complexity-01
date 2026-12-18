"""Independent checker of the 15-qubit affine partitions.
Consumes the certificate only. Uses exact column products, rank over F_3
and translated set partitions of the entire 15-dimensional label space.
"""
import json
from pathlib import Path
from itertools import combinations
from collections import Counter

def check_block(B):
    assert all(0<=s<65536 and s%2==0 for s in B)
    assert len(B)==len(set(B)) in (16,32,64)
    u=set(B)
    assert all(a^b^B[0] in u for a in B for b in B)
    R=[[1]*len(B)]
    for i,j in combinations(range(16),2):
        v=[1-2*(((s>>i)^(s>>j))&1) for s in B]
        assert sum(v)==0
        R.append(v)
    # Eliminate unit pivots without importing the character construction.
    col=0
    for j in range(len(B)):
        at=next(i for i in range(col,len(R)) if R[i][j]%3)
        R[col],R[at]=R[at],R[col]
        pivot=R[col]
        for k in range(col+1,len(R)):
            factor=(R[k][j]*pivot[j])%3
            if factor:R[k]=[(a-factor*b)%3 for a,b in zip(R[k],pivot)]
        col+=1
    assert col==len(B)
    return col

def group(rows):
    z=set(rows)
    assert len(z)==len(rows) and all(x^y in z for x in z for y in z)
    return z
def cover(menu,G):
    for partition in menu:
        assert sorted(sum(partition,[]))==sorted(G)
def reps(V,G):
    V=set(V)
    result=[]
    for r in sorted(V):
        if r not in V:continue
        rG={r^x for x in G}
        assert rG<=V
        V.difference_update(rG)
        result.append(r)
    assert not V
    return result
def solve(M,loss):
    # Return an explicit template index for each coset.
    c,r=divmod(loss,4)
    if r==1:
        assert c>0
        ids=[3]*(c-1)+[1,2]
    else:ids=[3]*c+([r-1] if r else [])
    assert len(ids)<=M
    return ids+[0]*(M-len(ids))
def run():
    root=Path(__file__).with_name('rigidity_affine.json')
    seed=json.loads(root.read_text(encoding='utf8'))['seed']
    seven=seed['seven']
    menus=[seed['scale0'],seed['scale1']]
    assert all(list(map(len,menu))==[8,6,5,4] for menu in menus)
    ranks=Counter(check_block(b) for P in [seven]+menus[0]+menus[1] for b in P)
    V=set(range(0,65536,2))
    G=[group(sum(menu[0],[])) for menu in menus]
    assert list(map(len,G))==[128,256]
    intervals=[]
    attained=set()
    for g,menu in zip(G,menus):
        cover(menu,g)
        T=reps(V,g)
        sizes=[len(p) for p in menu]
        assert all(sum(map(len,p))==len(g) for p in menu)
        # Each translated template is a checked partition of the same coset.
        # Store its exact bit mask, verified against the translated rows.
        masks=[]
        for r in T:
            options=[]
            for P in menu:
                union=sum(1<<((s^r)//2) for b in P for s in b)
                assert union.bit_count()==len(g)
                options.append(union)
            assert len(set(options))==1
            masks.append(options)
        M=len(T)
        for target in range(4*M,8*M+1):
            delta=8*M-target
            if delta==1:continue
            ids=solve(M,delta)
            assert sum(sizes[i] for i in ids)==target
            mask=0
            for options,i in zip(masks,ids):
                assert not (mask&options[i])
                mask|=options[i]
            assert mask==(1<<32768)-1
            attained.add(target)
        intervals.append([4*M,8*M,8*M-1])
    assert sorted(set(range(512,2049))-attained)==[1023,2047]
    # Reconstruct every block of the two missing ranks, independently of tags.
    def finish(blocks,target):
        L=sum(blocks,[])
        assert len(blocks)==target and len(L)==len(V) and set(L)==V
        attained.add(target)
        return dict(Counter(map(len,blocks)))
    big=group(sum(seven,[]))
    normal=next(b for b in seven if len(b)==16)
    U=group([v^normal[0] for v in normal])
    parts=seven[:]
    for r in reps(V,big):
        if r!=0:
            for j in reps(big,U):parts.append([r^j^v for v in U])
    c1=finish(parts,2047)
    together=group(sorted({a^b for a in G[0] for b in G[1]}))
    S=reps(V,together)
    assert len(S)>1
    parts=[]
    for k,r in enumerate(S):
        i=int(k!=0)
        for p,v in enumerate(reps(together,G[i])):
            choice=(2 if p==0 else 3) if k==0 else int(k==1 and p==0)
            parts.extend([[r^v^x for x in B] for B in menus[i][choice]])
    c2=finish(parts,1023)
    assert attained==set(range(512,2049))
    return dict(passed=True,qubits=15,local_ranks=dict(ranks),labels=len(V),
        ordinary_ranges_and_holes=intervals,bridge_size=len(together),cosets=len(S),
        exceptional_counts={'2047':c1,'1023':c2},tested_dimensions=len(attained),
        interval=[min(attained),max(attained)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
