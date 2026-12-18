"""Independent test of the eight-mode length-38 obstruction.
Python 3.10+. Verifies the supplied classification, not its exhaustiveness.
"""
from collections import defaultdict,Counter
from itertools import combinations,product,permutations
from pathlib import Path
import json
if not __debug__:raise RuntimeError("Run without -O")
def read(s):return json.loads(Path(__file__).with_name(s).read_text(encoding="utf-8-sig"))
def decode(row,d):
    assert len(row)==len(set(row)) and all(0<=i<3**d for i in row)
    return [tuple((i//(3**j))%3 for j in range(d)) for i in row]
def direct(S,d):
    V=list(product(range(3),repeat=d))
    right=sum(1<<i for i,v in enumerate(V) if sum(v)%3)
    miss={(j,a):sum(1<<i for i,v in enumerate(V) if v[j]!=a) for j in range(d) for a in range(3)}
    for row in S:
        acc=0
        for w in decode(row,d):
            term=(1<<len(V))-1
            for j,a in enumerate(w):term&=miss[j,a]
            acc^=term
        assert acc==right
def erase(x,j):return x[:j]+x[j+1:]
def anchor(A,w,sign,a):
    # Relative displacement. No canonical translation or column order.
    C=[tuple(sign*(c-b)%3 for c,b in zip(x,w)) for x in A]
    phases=[sign*(sum(x)+a)%3 for x in A]
    wt=[6-r.count(0) for r in C]
    col=[tuple(sorted(zip(t,phases,wt))) for t in zip(*C)]
    key=(sign*(sum(w)+a)%3,tuple(sorted(col)))
    return key,C,col
def match_rows(C,D,labels):
    H=defaultdict(list);G=defaultdict(list)
    for i,x in enumerate(C):H[x].append(i)
    for x,b in zip(D,labels):G[x].append(b)
    if H.keys()!=G.keys():return
    for x in H:
        if len(H[x])!=len(G[x]):return
    P=[set(permutations(G[x])) for x in H]
    for values in product(*P):
        A=[0]*len(C)
        for ids,s in zip(H.values(),values):
            for r,b in zip(ids,s):A[r]=b
        yield A
def audit(S):
    bank=defaultdict(list)
    inputs=[]
    for i,row in enumerate(S):
        V=decode(row,7)
        for j,a in product(range(7),range(3)):
            ids=[k for k,v in enumerate(V) if v[j]!=a]
            A=[erase(V[k],j) for k in ids]
            inputs.append((i,j,a,ids,A))
            for w,s in product(set(A),(1,-1)):
                key,C,col=anchor(A,w,s,a)
                bank[key].append((A,w,s,a,tuple(s*(V[k][j]-a)%3 for k in ids)))
    partial={};hist=Counter()
    for i,j,a,ids,A in inputs:
        K,C,col=min((anchor(A,w,1,a) for w in set(A)),key=lambda q:len(bank[q[0]]))
        M=set()
        for P,w,s,b,labels in bank[K]:
            _,Y,cy=anchor(P,w,s,b)
            options=[[r for r,y in enumerate(cy) if x==y] for x in col]
            for p in product(*options):
                if len(set(p))<6:continue
                U=[tuple(x[r] for r in p) for x in Y]
                for lab in match_rows(C,U,labels):
                    M.add(sum(1<<k for k,t in zip(ids,lab) if t==1))
        partial[i,j,a]=(sum(1<<k for k in ids),M)
        assert M
        hist["partial_signatures"]+=len(M)
    for i,j in product(range(len(S)),range(7)):
        for a,b in combinations(range(3),2):
            K,L=partial[i,j,a];T,N=partial[i,j,b]
            assert K|T==(1<<25)-1
            hist["axis_pairs"]+=1
            for g,h in product(L,N):
                if (g^h)&K&T:continue
                hist["agree"]+=1
                if (g|h).bit_count() in (12,13):hist["feasible"]+=1
    assert not hist["feasible"]
    return hist
data=read("catalog_rank_data.json")
result=read("catalog_rank.json")
S=result["size25_reps"]
assert len(S)==151 and all(len(r)==25 for r in S)
direct(data["R6"],6)
direct(data["R7"]+S,7)
print(json.dumps({"status":"ok","full_tables":len(data["R6"])+len(data["R7"])+len(S),**audit(S)}))

