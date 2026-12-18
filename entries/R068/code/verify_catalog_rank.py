"""Finite verification of rank(T_8) >=39 and the complete classification 
of size-25 supports of T_7. Requires Python 3.10+ and catalog_rank_data.json.

Inputs from restricted: minima 15,24 for T_6,T_7, orbit counts 1/804 for
T_6 at 15/16 and 5 for T_7 at 24, and the at-most-two-axes obstruction.
Every supplied orbit is rechecked. Use --verbose to trace progress.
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

def expand(d,R):
    # The three pure tensors on an axis-parallel line XOR to zero.
    out=set()
    for m in R:
        for i in idx(m):
            for j in range(d):
                z=3**j
                start=i-(i//z%3)*z
                line=(1|(1<<z)|(1<<(2*z)))<<start
                assert (m&line).bit_count()==1
                out.add(m^line)
    return out

def canon(m,d):
    X=[W(d)[i] for i in idx(m)]
    weights=[3**j for j in range(d)]
    col=[tuple(t.count(i) for i in (0,1,2)) for t in zip(*X)]
    sig=[(int(sum(w)%3==0),tuple(sorted(c[t] for c,t in zip(col,w))),tuple(sorted(sum(a!=b for a,b in zip(w,v)) for v in X))) for w in X]
    low=min(sig)
    best=None
    for k,w in enumerate(X):
        if sig[k]!=low:continue
        for e in (1,-1):
            h=sum(w)*e%3
            if h==2:continue
            I=defaultdict(list)
            for i,(j,c) in enumerate(zip(w,col)):
                I[(c[j],c[(j+e)%3],c[(j-e)%3])].append(i)
            for p in product(*(permutations(I[s]) for s in sorted(I))):
                order=sum(p,())
                val=sum(1<<sum(((e*(v[j]-w[j])+(h if not i else 0))%3)*weights[i] for i,j in enumerate(order)) for v in X)
                if best is None or val<best:best=val
    return best
def unpack(J):
    assert all(r==sorted(set(r)) for r in J)
    return [sum(1<<k for k in r) for r in J]
data=json.loads(Path(__file__).with_name("catalog_rank_data.json").read_text(encoding="utf-8-sig"))
R6=unpack(data["R6"])
R7=unpack(data["R7"])
for d,L,k,n in [(6,R6[:1],15,1),(6,R6[1:],16,804),(7,R7,24,5)]:
    for v in L:check(v,d,k)
    assert len(L)==len(set(canon(v,d) for v in L))==n
    out[f"seed_d{d}_size{k}"]=n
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

def make_masks(R,d):
    D=defaultdict(set)
    K={}
    for i,m in enumerate(R):
        V=digits(m,d)
        for j,a in product(range(d),range(3)):
            key,inv=prep(V,j,a)
            K[i,j,a]=(key,inv[0])
            D[key].update(mask for x,mask,e,*_ in inv)
    say('D',len(D),Counter((len(k),len(v)) for k,v in D.items()).most_common(30))
    L=defaultdict(list)
    for (i,j,a),(key,(order,_,e,*_)) in K.items():
        S=sum(1<<r for r in order)
        dup=[h for h in range(len(key)-1) if key[h]==key[h+1]]
        tmp=set()
        for mask in D[key]:
            masks=[sum(1<<r for r,t in zip(order,mask) if e*t%3==1)]
            for h in dup:
                masks.extend([m^((1<<order[h])|(1<<order[h+1])) for m in masks])
            tmp.update(masks)
        L[i,j].append((S,tmp))
    return L
def filterx(R,d,N):
    L=make_masks(R,d)
    result=[]
    sizes=Counter()
    for i,m in enumerate(R):
        l=m.bit_count(); lim=N-l
        cols=sorted(range(d),key=lambda j:sum(len(L[i,j][a][1])<<(l-L[i,j][a][0].bit_count()) for a in range(3)))
        V=digits(m,d)
        P=set()
        for s,X in L[i,cols[0]]:
            unknown=list(idx(((1<<l)-1)^s))
            for x in X:
                for k in range(max(0,l-lim-x.bit_count()),min(len(unknown),lim-x.bit_count())+1):
                    P.update(x+sum(1<<t for t in v) for v in combinations(unknown,k))
        sizes[0]+=len(P)
        for t,j in enumerate(cols[1:]):
            P={x for x in P if any((x&s) in X for s,X in L[i,j])}
            sizes[t+1]+=len(P)
        result.append(sorted(P))
    say('filter',sizes,Counter(len(v) for v in result).most_common(30))
    out["hidden_labels_after_each_axis"]=[sizes[x] for x in range(d)]
    out["hidden_labels"]=sum(map(len,result))
    return result

def delete(w,j):return w[:j]+w[j+1:]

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
    def get(i,H,j):
        for a in range(3):
            key,(order,_,e,p,w,h)=K[i,j,a]
            mask=tuple((1 if (H>>u&1) else 2)*e%3 for u in order)
            E=D[key].get(mask)
            if not E:continue
            pinv=[p.index(x) for x in range(d-1)]
            for V in E:
                U=tuple(sorted(tuple((e*(v[k]-(h if k==0 else 0))+w[x]-(a if x==0 else 0))%3 for x,k in enumerate(pinv)) for v in V))
                yield a,U
    return get

def pair_options(j,k,d,L):
    if j>k:j,k=k,j
    for a,U in L[j]:
        for b,V in L[k]:
            i=k-1;l=j
            P=defaultdict(list);Q=defaultdict(list)
            for x in U:
                if x[i]!=b:P[delete(x,i)].append(x[i])
            for x in V:
                if x[l]!=a:Q[delete(x,l)].append(x[l])
            if len(P)!=len(Q) or any(len(Q[x])!=len(P[x]) for x in P):continue
            h=sum(len(p) for p in P.values())
            # U projects L restricted to j != a; entries with k=b leave j undecided.
            free1=[(x[:j]+((a+1)%3,)+x[j:],x[:j]+((a+2)%3,)+x[j:]) for x in U if x[k-1]==b]
            free2=[(x[:k]+((b+1)%3,)+x[k:],x[:k]+((b+2)%3,)+x[k:]) for x in V if x[j]==a]
            def insert(z,s,t):
                return z[:j]+(s,)+z[j:k-1]+(t,)+z[k-1:]
            fixed=[tuple(tuple(insert(z,s,t) for s,t in zip(perm,P[z])) for perm in set(permutations(Q[z]))) for z in P]
            for parts in product(*fixed):
                core=sum(parts,())
                for v in product(*(free1+free2)):
                    yield j,k,a,b,core+v
def residual(X,d,H):
    return target(d,2)^tensor([w for l,w in enumerate(X) if not H>>l&1],d)
def clean(U,d):
    return all(len(set(delete(w,j) for w in U))==len(U) for j in range(d))
def fill(j,k,a,b,rem,V,d,T,L,X):
    if not rem:
        if not V:yield ()
        return
    if not V:return
    # Any omitted term must agree on the omitted coordinates.
    def go(extra,fixed,rem,V):
        if not rem:
            if not V:yield extra
            return
        if not V:return
        if len(fixed)==d:
            if rem==1:
                y=tuple(fixed[i] for i in range(d))
                if y not in X and tensor([y],d)==V:
                    yield extra+(y,)
            return
        l=min((i for i in range(d) if i not in fixed),key=lambda i:len(L[i]))
        for c,B in L[l]:
            U=[delete(w,l) for w in T+extra if w[l]!=c]
            if any(z not in B for z in U):continue
            H=[z for z in B if z not in U]
            if len(H)>rem or any(z[i-(i>l)]!=v for z in H for i,v in fixed.items()):continue
            Z=[(z[:l]+((c+1)%3,)+z[l:],z[:l]+((c+2)%3,)+z[l:]) for z in H]
            for Q in product(*Z):
                if any(x in X for x in Q) or not clean(T+extra+Q,d):continue
                yield from go(extra+Q,{**fixed,l:c},rem-len(Q),V^tensor(Q,d))
    yield from go((),{j:a,k:b},rem,V)
@lru_cache(maxsize=500000)
def symbols(U,j):
    return [tuple(sorted(delete(w,j) for w in U if w[j]!=a)) for a in range(3)]
def ac(L,nt):
    order=sorted(range(len(L)),key=lambda j:len(L[j]))
    for j in order:
        for k in order:
            if j==k:continue
            x,y=k-(k>j),j-(j>k)
            mark=defaultdict(lambda:nt+1)
            for a,U in L[j]:
                for b,h in enumerate(symbols(U,x)):
                    t=a,b,h
                    mark[t]=min(mark[t],len(U)-len(h))
            L[k]=[(b,V) for b,V in L[k] if any(len(V)+mark[a,b,h]<=nt for a,h in enumerate(symbols(V,y)))]
            if not L[k]:return False
    return True
@lru_cache(maxsize=200000)
def tensor_one(d,w):return terms(d)[code(w)]
def tensor(S,d):return reduce(xor,(tensor_one(d,w) for w in S),0)
@lru_cache(None)
def one(d):return {p:w for p,w in zip(terms(d),W(d))}
def solve(R,d,N,labels):
    get=all_options(R,d)
    count=Counter();pairs=Counter();sol=set()
    def solutions(i,m,H):
        X=digits(m,d)
        nt=N-len(X)
        U=tuple(((1 if H>>l&1 else 2),)+w for l,w in enumerate(X))
        if not clean(U,d+1):return
        L=[list(get(i,H,j)) for j in range(d)]
        if min(map(len,L))==0:return
        if not ac(L,nt):return
        count['passes']+=1
        j,k=sorted(range(d),key=lambda t:len(L[t]))[:2]
        tt=residual(X,d,H)
        for j,k,a,b,T in pair_options(j,k,d,L):
            rem=nt-len(T)
            if rem<0 or rem>nt:continue
            pairs[rem]+=1
            V=tt^tensor(T,d)
            if rem==0 and V:continue
            if rem==1 and V not in one(d):continue
            if not clean(T,d) or any(v in X for v in T):continue
            if any(not any(tuple(sorted(delete(w,l) for w in T if w[l]!=c))==V if rem==0 else all(delete(w,l) in V for w in T if w[l]!=c) for c,V in L[l]) for l in range(d) if l not in (j,k)):continue
            count[('checked',rem)]+=1
            V=tt^tensor(T,d)
            for extra in fill(j,k,a,b,rem,V,d,T,L,X):
                words=U+tuple((0,)+x for x in T+extra)
                if not clean(words,d+1):continue
                m=encode(words)
                check(m,d+1,N)
                yield m
    for i,m in enumerate(R):
        for jj,h in enumerate(labels[i]):
            if i==0 and jj%50==0:say('first',jj,count['solutions'],count['passes'],pairs)
            for z in solutions(i,m,h):
                count['solutions']+=1
                sol.add(canon(z,d+1))
        if i%100==0:say('many',i,len(sol),count['passes'],count['solutions'])
    say('results',count,pairs,len(sol))
    out["passes_pair_filter"]=count["passes"]
    out["clean_reconstructions_with_repetition"]=count["solutions"]
    return sorted(sol)

def join(D):
    A=set()
    for i,j in combinations(range(3),2):
        S,V=D[i];T,U=D[j]
        K=S&T
        assert S|T==(1<<25)-1
        G=defaultdict(list)
        for y in U:G[y&K].append(y)
        for x in V:
            for y in G[x&K]:
                u=x|y
                if u.bit_count() in (12,13):A.add(u)
    return A


def search38(R):
    # If a size-38 minimal support exists, at least six axes admit
    # profile (25,25,26). Fix a 25-projection X on the first such axis
    # and compare it with BOTH size-25 projections on a second one.
    L=make_masks(R,7)
    hist=Counter()
    for i in range(len(R)):
        masks=Counter(x for j in range(7) for x in join(L[i,j]))
        hist[max(masks.values(),default=0)]+=1
    out["other_compatible_axes_histogram"]=dict(hist)
    assert max(hist)<5
    out["rank_T8_lower"]=39

labels=filterx(R6,6,25)
clean7=solve(R6,6,25,labels)
more={canon(v,7) for v in expand(7,R7)}
all7=sorted(set(clean7)|more)
for v in all7:check(v,7,25)
assert set(clean7).isdisjoint(more)
assert all(clean(digits(v,7),7) for v in clean7)
assert all(not clean(digits(v,7),7) for v in more)
out.update(size25_no_distance_1=len(clean7),size25_distance_1=len(more),size25_total=len(all7))
say("T7 orbits",len(clean7),len(more),len(all7))
out["size25_reps"]=[list(idx(v)) for v in all7]
search38(all7)
print(json.dumps(out,indent=2))

