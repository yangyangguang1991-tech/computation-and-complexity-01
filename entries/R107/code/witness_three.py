"""Two selected three-error examples. NumPy, signed 64-bit exact Walsh convolution."""
import numpy as np
from random import Random
from itertools import combinations
from pathlib import Path
from math import comb
from hashlib import sha256
import json
rng=Random(93125)
def rank(rows):
    b={}
    for u in rows:
        while u:
            k=u&-u
            if k in b:u^=b[k]
            else:b[k]=u;break
    return len(b)
def graph(n):
    a=[0]*n
    for i,j in combinations(range(n),2):
        if rng.getrandbits(1):
            a[i]|=1<<j;a[j]|=1<<i
    return [(v,1<<i) for i,v in enumerate(a)]
def labels(C,full):
    return [[a,b,a^b] if full else [a] for a,b in C]
def ball(C,full):
    # Use distinct sites by updating weight in descending order.
    L=[[0],[],[],[]]
    for E in labels(C,full):
        for j in [3,2,1]:
            L[j].extend(v^e for v in L[j-1] for e in E)
    return set().union(*L)
def conv(A,r):
    # WHT is its unnormalised inverse. No integer can exceed 2^r |A|^2 here.
    assert (1<<r)*len(A)**2<1<<63
    a=np.zeros(1<<r,dtype=np.int64)
    a[list(A)]=1
    for i in range(2):
        for j in range(r):
            v=a.reshape(-1,2,1<<j)
            w=v[:,0].copy()
            np.add(w,v[:,1],out=v[:,0])
            np.subtract(w,v[:,1],out=v[:,1])
        if i==0:
            assert int(a[0])==len(A);a*=a
    assert not (a&((1<<r)-1)).any()
    a>>=r
    assert int(a[0])==len(A)==int(a.max()) and int(a.min())>=0 and int(a.sum())==len(A)**2
    return a
def reduce(C,A,r,gap):
    assert gap and all((x^gap) not in A for x in A)
    bit=gap&-gap;top=1<<(r-1)
    def one(x):
        if x&bit:x^=gap
        if x&top:x^=top|bit
        return x
    return [(one(x),one(z)) for x,z in C],{one(x) for x in A}
def final(C,r,full):
    n=len(C)
    rows=[]
    for j in range(r):
        x=sum(((b>>j)&1)<<i for i,(a,b) in enumerate(C))
        z=sum(((a>>j)&1)<<i for i,(a,b) in enumerate(C))
        rows.append(x+(z<<n))
    assert rank(rows)==r
    def pair(a,b):return ((a&(b>>n))^(b&(a>>n))).bit_count()%2
    assert all(not pair(a,b) for a,b in combinations(rows,2))
    # Rebuild using an independent enumeration of unordered subsets of display labels.
    E=[(x,((j&1)<<i)|((j>>1)<<(n+i)),i) for i,G in enumerate(labels(C,full)) for j,x in enumerate(G,1)]
    W={0:0}
    for (x,a,i) in E:W[x]=a
    for (x,a,i),(y,b,j) in combinations(E,2):
        if i!=j:W[x^y]=a^b
    for (x,a,i),(y,b,j),(z,c,k) in combinations(E,3):
        if i!=j and j!=k:W[x^y^z]=a^b^c
    assert len(W)==sum((3 if full else 1)**k*comb(n,k) for k in range(4))
    for (x,a,i),(y,b,j),(z,c,k),(w,d,l) in combinations(E,4):
        if i==j or j==k or k==l:continue
        if x^y^z^w not in W:continue
        v=a^b^c^d^W[x^y^z^w]
        sites=[(i,((v>>i)&1)+2*((v>>(i+n))&1)) for i in range(n) if (v|(v>>n))>>i&1]
        if len(sites)==7 and rank(rows+[v])==r+1:
            assert all(not pair(h,v) for h in rows)
            return set(W),sites
    raise AssertionError('no weight seven witness')
def construct(n,full,target):
    r0=n if full else 25
    size=sum((3 if full else 1)**i*comb(n,i) for i in range(4))
    while True:
        C=graph(n) if full else [(rng.randrange(1<<r0),0) for i in range(n)]
        A=ball(C,full)
        if len(A)==size and rank([v for c in C for v in c])==r0:break
    start=C
    history=[]
    r=r0
    while r>target:
        for step in range(1000000):
            w=rng.randrange(1,1<<r)
            if all((x^w) not in A for x in A):break
        else:raise AssertionError('gap search')
        C,A=reduce(C,A,r,w)
        history.append([r,w,step+1])
        r-=1
        assert len(A)==size
    while True:
        v=conv(A,r)
        if v.min()>0:break
        w=int(v.argmin())
        C,A=reduce(C,A,r,w)
        history.append([r,w,0]);r-=1
        del v
    W,word=final(C,r,full)
    assert W==A
    single=[0]+[x for c in labels(C,full) for x in c]
    double={x^y for x in single for y in single}
    hole5=next(x for x in range(1,1<<r) if all((x^y) not in W for y in double))
    return dict(model='P' if full else 'X',n=n,rank=r,logical=n-r,singles_to_triples=len(W),covered=len(v),
                counts_sha256=sha256(v.astype("<u4").tobytes()).hexdigest(),gap_weight_5=hole5,minimum=int(v.min()),total=int(v.sum()),weight_seven=word,initial=start,steps=history,columns=C)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    R=[]
    for triple in [(45,False,19),(28,True,24)]:
        rec=construct(*triple)
        print({k:v for k,v in rec.items() if k not in ('initial','columns')},flush=True)
        R.append(rec)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(passed=True,examples=R),indent=1)+'\n',encoding='utf8')
