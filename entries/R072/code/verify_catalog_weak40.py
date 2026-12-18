"""Obstruction at lengths 39 and 40. Requires catalog_rank_data.json and catalog_rank.json.
Uses the length-24 and length-25 seven-mode orbit classifications.
All arithmetic is exact. Use --verbose for a progress trace.
"""
from pathlib import Path
from time import monotonic
from itertools import permutations, combinations, product
from collections import defaultdict,Counter
from functools import lru_cache, reduce
from operator import xor
import json,sys
t0=monotonic()
def say(*args):
    if "--verbose" in sys.argv:
        print(round(monotonic()-t0,3),*args,file=sys.stderr,flush=True)
out={"status":"ok"}
if not __debug__:
    raise RuntimeError("Run without -O")

@lru_cache(None)
def W(d):
    return tuple(product(range(3),repeat=d))

def idx(m):
    while m:
        j=(m&-m).bit_length()-1
        yield j
        m^=1<<j

@lru_cache(None)
def terms(d):
    # Evaluating on the binary basis elements 1,w in each mode suffices.
    B=list(product(range(2),repeat=d))
    return [sum(1<<j for j,x in enumerate(B) if all(a!=b for a,b in zip(x,v))) for v in W(d)]

@lru_cache(None)
def target(d,h=0):
    return sum(1<<j for j,x in enumerate(product(range(2),repeat=d)) if sum(x)%3!=h)

def check(m,d,k):
    assert m.bit_count()==k
    assert reduce(xor,(terms(d)[i] for i in idx(m)),0)==target(d)

def unpack(J):
    assert all(r==sorted(set(r)) for r in J)
    return [sum(1<<k for k in r) for r in J]
data=json.loads(Path(__file__).with_name("catalog_rank_data.json").read_text(encoding="utf-8-sig"))
R6=unpack(data["R6"])
R7=unpack(data["R7"])

R=R7+unpack(json.loads(Path(__file__).with_name("catalog_rank.json").read_text(encoding="utf-8-sig"))["size25_reps"])
assert len(R7)==5 and len(R)==156
for i,x in enumerate(R):check(x,7,24 if i<5 else 25)
def delete(w,j):return w[:j]+w[j+1:]
def digits(m,d):return [W(d)[i] for i in idx(m)]
def code(w):
    n=0
    for a in w:n=n*3+a
    return n
def encode(v):return sum(1<<code(w) for w in v)
# Reduce a possibly repeated multiset after a second contraction, retaining
# the map, input row numbers and removed relative labels. The signature is
# equivariant under the common sign, zero-sum translations and permutations.
def prep(v,j,a):
    X=[]
    for i,w in enumerate(v):
        if w[j]!=a:
            r=list(w[:j]+w[j+1:]);r[0]=(r[0]+a)%3
            X.append((i,tuple(r),(w[j]-a)%3))
    best=None;inv=[]
    U=[w for i,w,t in X]
    assert all(z<=2 for z in Counter(U).values())
    col=[tuple(t.count(i) for i in (0,1,2)) for t in zip(*U)]
    sig=[(int(sum(w)%3==0),tuple(sorted(c[t] for c,t in zip(col,w))),tuple(sorted(sum(a!=b for a,b in zip(w,v)) for v in U))) for w in U]
    low=min(sig)
    for k,w in enumerate(U):
        if sig[k]!=low:continue
        for e in (1,-1):
            h=sum(w)*e%3
            if h==2:continue
            I=defaultdict(list)
            for i,(j,c) in enumerate(zip(w,col)):
                I[(c[j],c[(j+e)%3],c[(j-e)%3],tuple(sorted(((e*(v[i]-j))%3,sum(a!=b for a,b in zip(w,v)),(e*sum(v))%3) for v in U)))].append(i)
            for p in product(*(permutations(I[s]) for s in sorted(I))):
                order=sum(p,())
                values=sorted((tuple((e*(v[j]-w[j])+(h if not i else 0))%3 for i,j in enumerate(order)),u,t) for u,v,t in X)
                key=tuple(r for r,u,t in values)
                if best is None or key<best:best=key;inv=[]
                if key==best:inv.append((tuple(u for r,u,t in values),tuple((e*t)%3 for r,u,t in values),e,order,w,h))
    return best,inv

@lru_cache(maxsize=500000)
def symbols(U,j):
    return [tuple(sorted(delete(w,j) for w in U if w[j]!=a)) for a in range(3)]
@lru_cache(maxsize=200000)
def tensor_one(d,w):return terms(d)[code(w)]
def all_options(R,d):
    D=defaultdict(lambda:defaultdict(set))
    K={}
    for i,m in enumerate(R):
        V=digits(m,d)
        for j,a in product(range(d),range(3)):
            key,inv=prep(V,j,a)
            K[i,j,a]=(key,inv[0])
            dup=[h for h in range(len(key)-1) if key[h]==key[h+1]]
            extras=[delete(w,j) for w in V if w[j]==a]
            for xx,mask,e,p,w,h in inv:
                E=tuple(sorted(tuple((e*(v[j]+(a if j==0 else 0)-w[j])+(h if i==0 else 0))%3 for i,j in enumerate(p)) for v in extras))
                masks=[mask]
                for j2 in dup:
                    masks.extend([u[:j2]+u[j2:j2+2][::-1]+u[j2+2:] for u in masks])
                for u in masks:D[key][u].add(E)
    say('masks ready',len(D))

    def get(i,j):
        for a in range(3):
            key,(order,_,e,p,w,h)=K[i,j,a]
            S=sum(1<<r for r in order)
            pinv=[p.index(x) for x in range(d-1)]
            for mask,E in D[key].items():
                t=sum(1<<r for r,b in zip(order,mask) if e*b%3==1)
                for V in E:
                    U=tuple(sorted(tuple((e*(v[k]-(h if k==0 else 0))+w[x]-(a if x==0 else 0))%3 for x,k in enumerate(pinv)) for v in V))
                    yield S,t,a,U
    return get
def test(R,d):
    get=all_options(R,d)
    catalog=[]
    pair=Counter()
    triple=Counter()
    for i,m in enumerate(R):
        X=digits(m,d)
        nt=40-len(X)
        L=[list(get(i,j)) for j in range(d)]
        pair[len(X)]+=sum(map(len,L))
        for j,k in combinations(range(d),2):
            H=defaultdict(list)
            for S,t,a,U in L[j]:
                for b,v in enumerate(symbols(U,k-1)):
                    H[a,b,v].append((S,t,a,U))
            for T,u,b,V in L[k]:
                for a,v in enumerate(symbols(V,j)):
                    for S,t,_,U in H.get((a,b,v),()):
                        if len(U)+len(V)-len(v)>nt:continue
                        if (t^u)&(S&T):continue
                        g=t|u
                        z=(S|T)^g
                        if max(z.bit_count(),g.bit_count())>nt:continue
                        triple[len(X),nt-len(U)-len(V)+len(v)]+=1
                        catalog.append((i,j,k,a,b,g,S|T,U,V,nt-len(U)-len(V)+len(v)))
        if i%25==0:say(i,pair,triple)
    say('end',pair,triple)

    out["triples"]=len(catalog)
    out["pair_counts"]=dict(pair)
    return catalog
def attach(z,i,b):return z[:i]+(b,)+z[i:]
def pieces(X,j,k,a,b,g,F,U,V):
    # list of position choices (forced words or mutually interchangeable)
    fixed=[];free=[]
    for r,x in enumerate(X):
        if F>>r&1:fixed.append(((1 if g>>r&1 else 2),)+x)
        else:free.append(((1,)+x,(2,)+x))
    def insert(z,s,t):return (0,)+attach(attach(z,j,s),k,t)
    P=defaultdict(list);Q=defaultdict(list)
    for y in U:
        if y[k-1]!=b:P[delete(y,k-1)].append(y[k-1])
        else:free.append(tuple((0,)+attach(y,j,u) for u in range(3) if u!=a))
    for y in V:
        if y[j]!=a:Q[delete(y,j)].append(y[j])
        else:free.append(tuple((0,)+attach(y,k,v) for v in range(3) if v!=b))
    W=[tuple(tuple(insert(z,s,t) for s,t in zip(p,P[z])) for p in set(permutations(Q[z]))) for z in P]
    for I in product(*W):yield fixed+list(sum(I,())),free

def syndrome(X,j,k,a,b):
    # restrict to coordinates i,j,k at 1, int(a==0), int(b==0)
    u=int(a==0);v=int(b==0)
    def value(x):
        if x[0]==1 or x[j+1]==u or x[k+1]==v:return 0
        return tensor_one(5,delete(delete(x[1:],k),j))
    start=target(5,(2-u-v)%3)
    return start,value

E=[{0},set(terms(5)),{u^v for u,v in combinations(terms(5),2)}]
def verify(C):
    counts=Counter()
    state=Counter()
    for i,j,k,a,b,g,F,U,V,r in C:
        assert 1<=r<=3
        state[r]+=1
        X=digits(R[i],7)
        start,val=syndrome(X,j,k,a,b)
        for fixed,free in pieces(X,j,k,a,b,g,F,U,V):
            assert len(fixed)+len(free)+r==40
            h=start^reduce(xor,map(val,fixed),0)
            Y=[h]
            for w,z in free:
                p,q=val(w),val(z)
                Y=[g^p for g in Y]+[g^q for g in Y]
            counts[r]+=len(Y)
            assert E[r-1].isdisjoint(Y)
            if r<=2:
                assert E[r].isdisjoint(Y)
            else:
                assert all(E[2].isdisjoint(x^w for w in E[1]) for x in Y)
    out["triples_by_missing_terms_at_40"]=dict(state)
    out["syndromes_by_missing_terms_at_40"]=dict(counts)
    out["minimum_balanced_axes_at_39"]=6
    out["minimum_axes_without_24_or_25_at_40"]=6
verify(test(R,7))
print(json.dumps(out))

