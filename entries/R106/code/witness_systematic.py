"""Generate exact finite witnesses over the binary field. No external modules."""
from random import Random
from itertools import combinations
from math import comb
from pathlib import Path
import json
rng=Random(93015877)
def form(x,y,n):
    return (((x>>n)&y)^((y>>n)&x)).bit_count()&1
def generators(n,r,pauli):
    # Prescribe X error syndrome columns as an identity block and a tail.
    # Complete the alternating commutator by solving a triangular system.
    used={0}|{1<<i for i in range(r)}
    tail=[]
    h=[0]*r
    lim=1<<r
    def valid(a,b):return b not in used and (a^b) not in used
    for i in range(n-r):
        a=rng.randrange(lim)
        while a in used:a=rng.randrange(lim)
        used.add(a)
        b=0
        if pauli:
            b=rng.randrange(lim)
            while not valid(a,b):b=rng.randrange(lim)
            used.update((b,a^b))
            for j in range(r):
                if (b>>j)&1:h[j]^=a
                if (a>>j)&1:h[j]^=b
        tail.append((a,b))
    head=[]
    for i in range(r):
        a=1<<i
        b=0
        if pauli:
            low=sum((((h[i]>>j)&1)^((head[j][1]>>i)&1))<<j for j in range(i))
            for trial in range(12):
                b=low^(rng.randrange(1<<(r-i))<<i)
                if valid(a,b):break
            else:return [],[(0,0)]*n
            used.update((b,a^b))
        head.append((a,b))
    C=head+tail
    rows=[sum((((a>>j)&1)<<(n+i))^(((b>>j)&1)<<i) for i,(a,b) in enumerate(C)) for j in range(r)]
    assert not any(form(x,y,n) for x,y in combinations(rows,2))
    return rows,C
def pivot(V):
    rows={}
    for v in V:
        while v:
            q=v.bit_length()-1
            if q not in rows:rows[q]=v;break
            v^=rows[q]
    return rows
def split(rows,vs,n,pauli):
    # A linear functional on physical error labels, zero on rows, one on cross errors.
    A=pivot([v<<1 for v in rows]+[(v<<1)^1 for v in vs])
    if 0 in A:return None
    sol=0
    for q,v in sorted(A.items()):
        if (v&1)^(((v>>1)&sol).bit_count()&1):sol|=1<<(q-1)
    D=(sol>>n)^((sol&((1<<n)-1))<<n)
    if not pauli:assert not (D&((1<<n)-1))
    if len(pivot(rows+[D]))!=len(rows)+1:return None
    assert all(not form(x,D,n) for x in rows) and all(form(x,D,n) for x in vs)
    return D
def hunt(n,r,pauli,wanted,limit):
    found=[]
    for trial in range(1,limit+1):
        rows,C=generators(n,r,pauli)
        L=[]
        for i,(a,b) in enumerate(C):
            L.append((a,1<<i,i))
            if pauli:L.extend([(b,1<<(i+n),i),(a^b,(1<<i)|(1<<(i+n)),i)])
        if len(set([x[0] for x in L]+[0]))!=len(L)+1:continue
        if len(pivot(rows))!=r:continue
        syn={0:0}
        for a,u,_ in L:syn[a]=u
        H=sorted(set(range(1,1<<r))-{x^y for x in syn for y in syn})
        if len(H) not in {k for k,t in wanted}:continue
        pairs={x^y:(x,y) for x,y in combinations(H,2)}
        if set(pairs).intersection(H) or len(pairs)!=comb(len(H),2):continue
        T=[]
        for c in range(1<<r):
            B=[(x,syn[c^x]) for x in H if (c^x) in syn]
            if len(B)>=3:
                for tr in combinations(B,3):T.append((c,tr))
        if (len(H),len(T)) not in wanted:continue
        if T and len({((u|(u>>n))&((1<<n)-1)) for _,u in T[0][1]})!=3:continue
        A={a:[syn[a]] if a in syn else [] for a in pairs}
        for (x,u,i),(y,v,j) in combinations(L,2):
            if i!=j and x^y in A:A[x^y].append(u^v)
        assert all(A.values())
        for remove in ([h for h,x in T[0][1]] if T else [None]):
            B=[x for x in H if x!=remove]
            vs=[v for x,y in combinations(B,2) for v in A[x^y]]
            D=split(rows,vs,n,pauli)
            if D is None:continue
            item=dict(model='P' if pauli else 'X',n=n,r=r,trial=trial,columns=C,
                      holes=H,triangles=T,deleted=remove,D=D,retained=B,
                      crossing_errors=len(vs),twice_ratio=2+len(B))
            found.append(item)
            print({k:v for k,v in item.items() if k!='columns'},flush=True)
            wanted.remove((len(H),len(T)))
            break
        if not wanted:break
    return found
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    records=[]
    for case in [(236,12,False),(172,14,True)]:
        records+=hunt(*case,{(3,0),(5,1)},2500)
    assert len(records)==4
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(examples=records),indent=1)+'\n',encoding='utf8')
