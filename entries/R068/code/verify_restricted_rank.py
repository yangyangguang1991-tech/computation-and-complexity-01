"""Enumerate minimum supports of T7 and verify 38 <= rank(T8) <= 42.
Python 3.10+, optional NumPy for the largest finite filter. Standalone.
"""
from itertools import permutations
from collections import defaultdict,Counter
from array import array
import json,sys
try:
    import numpy as np
except ImportError:
    np=None
out={"status":"ok"}
def log(*args):
    if "--verbose" in sys.argv: print(*args, file=sys.stderr,flush=True)
from itertools import combinations, product
from functools import lru_cache, reduce
from operator import xor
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

def base3(k):
    z=terms(3)
    return {sum(1<<i for i in I) for I in combinations(range(27),k)
            if reduce(xor,(z[i] for i in I),0)==target(3)}

@lru_cache(None)
def generators(d):
    # Adjacent permutations and displacement (+1,-1) on the first pair.
    def code(x):
        j=0
        for u in x:
            j=3*j+u
        return 1<<j
    G=[]
    for i in range(d-1):
        G.append([code(x[:i]+(x[i+1],x[i])+x[i+2:]) for x in W(d)])
    G.append([code(((x[0]+1)%3,(x[1]-1)%3)+x[2:]) for x in W(d)])
    assert all(len(set(g))==3**d for g in G)
    return G

counts={}
def orbit(d,k,seeds):
    seen=set()
    reps=[]
    for m in sorted(seeds):
        check(m,d,k)
        if m in seen:
            continue
        seen.add(m)
        reps.append(m)
        Q=[m]
        while Q:
            I=list(idx(Q.pop()))
            for g in generators(d):
                v=0
                for i in I:
                    v|=g[i]
                if v not in seen:
                    seen.add(v)
                    Q.append(v)
    counts[f"d{d}_k{k}"]=[len(reps),len(seen)]
    return reps,seen

def phase2(d,S):
    # Subtract 1 at the first label. Blocks [0,1,2] become [1,2,0].
    n=3**(d-1)
    return [(m>>n)|((m&((1<<n)-1))<<(2*n)) for m in S]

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

def splice(d,R,V,c):
    # R holds phase-0 representatives for the smallest contraction.
    # V holds every phase-2 decomposition for the middle contraction.
    n=3**(d-1)
    out=set()
    for x in R:
        for y in V:
            if (x^y).bit_count()==c:
                out.add(((x&y)<<(2*n))|((x&~y)<<n)|(y&~x))
    return out

def step(d,k,lower,prev,expansion=()):
    # Enumerate all profiles 2k=a+b+c, lower<=a<=b<=c.
    Y=expand(d,expansion)
    for a in range(lower,2*k//3+1):
        for b in range(a,(2*k-a)//2+1):
            c=2*k-a-b
            if a+b<c:    # triangle inequality for symmetric difference
                continue
            Y |= splice(d,prev[a][0],prev[b][1],c)
    # Normalizing the two smallest indices (u,v) to (0,1) can use
    # simultaneous negation. Restore its images before closing orbits.
    refl=[1<<int("".join(str(-b%3) for b in v),3) for v in W(d)]
    Y |= {sum(refl[i] for i in idx(m)) for m in Y}
    R,H=orbit(d,k,Y)
    return R,phase2(d,H)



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
def canonicalize(S,d):
    R=set()
    for i,m in enumerate(S):
        R.add(canon(m,d))
        if i%10000==0:log('canon',d,i,len(R))
    log('reps',d,len(S),len(R))
    return R

D={}
for k in range(3,7):
    S=base3(k)
    R,H=orbit(3,k,S)
    D[k]=R,phase2(3,H)
log('3',counts)
assert step(4,5,3,D)==([],[])
A={6:step(4,6,3,D)}
A[7]=step(4,7,3,D,A[6][0])
def expandraw(d,R):
    out=set()
    for m in R:
        for i in idx(m):
            for j in range(d):
                z=3**j
                start=i-(i//z%3)*z
                line=(1|(1<<z)|(1<<(2*z)))<<start
                if (m&line).bit_count()==1:out.add(m^line)
    return out
expand=expandraw
A[8]=step(4,8,3,D,A[7][0])
log('4',counts)
B={9:step(5,9,6,A)}
B[10]=step(5,10,6,A,B[9][0])
log('5',counts)
Y=expandraw(5,B[10][0])
for a,b,c in [(6,6,10),(6,7,9),(6,8,8),(7,7,8)]:
    Y |= splice(5,A[a][0],A[b][1],c)
    log(5,11,a,b,c,len(Y))

def reflect(x,d):
    return sum(1<<W(d).index(tuple(-i%3 for i in W(d)[j])) for j in idx(x))
def seed6(R):
    R=sorted(set(R)|{reflect(x,5) for x in R})
    seeds=set()
    for a,b,c in [(9,9,14),(9,10,13),(10,10,12)]:
        seeds|=splice(6,B[a][0],B[b][1],c)
        log("seed6",a,b,c,len(seeds))
    seeds|=splice(6,R,B[9][1],12)
    log("seed6",11,9,12,len(seeds))
    bank=B[10][1]
    size=243
    pts=[array('I') for i in range(size*size)]
    for i,v in enumerate(bank):
        for a,b in combinations(idx(v),2):
            pts[a*size+b].append(i)
    log("pairs",sum(map(len,pts)),len(R))
    for i,x in enumerate(R):
        L=list(idx(x))
        for j in range(0,11,3):
            for a,b in combinations(L[j:j+3],2):
                for k in pts[a*size+b]:
                    y=bank[k]
                    if (x&y).bit_count()==5:
                        seeds.add(((x&y)<<486)|((x&~y)<<243)|(y&~x))
        if i%1000==0:log("seed6 11 10 11",i,len(seeds))
    return seeds

R=canonicalize(Y,5)
assert len(R)==3699
for x in R:check(x,5,11)
assert step(6,14,9,B)==([],[])
C={15:step(6,15,9,B)}
assert counts['d6_k15']==[1,14580]
R15=C[15][0][0]
assert step(7,23,15,C)==([],[])
seeds=seed6(R)
seeds|=expand(6,[R15])
R16=sorted(canonicalize(seeds,6))
for m in R16:check(m,6,16)
assert len(R16)==804
out.update(rank5_length11_orbits=len(R),rank6_length16_orbits=len(R16),small_orbits=counts)
del A,B,Y,seeds

def lift(x,y,h,d=6):
    n=3**d
    return ((x&y)<<(h*n))|((x&~y)<<((3-h)*n))|(y&~x)
def rop(m,d):
    X=[W(d)[i] for i in idx(m)]
    pf=[tuple(sorted(c.count(j) for j in range(3))) for c in zip(*X)]
    dist=Counter(tuple(i for i,(a,b) in enumerate(zip(u,w)) if a!=b) for u,w in combinations(X,2))
    return pf,{s:d for s,d in dist.items() if len(s)<=2}

# Cases with a 15-term contraction. A partner has length 15 or 16.
SA=splice(7,[R15],C[15][1],18)
SB=splice(7,R16,C[15][1],17)
Y1=phase2(6,C[15][1])
SB.update(lift(x,y,1) for x in R16 for y in Y1 if (x&y).bit_count()==7)
for v in SA|SB:check(v,7,24)
NA=canonicalize(SA,7);NB=canonicalize(SB,7)
log("AB",len(NA),len(NB))

def fingerprint_std(R):
    # Packed low/high lanes. Each summand uses at most 16 bits and
    # at most 14 summands enter a lane before cubing.
    from random import Random
    rand=Random(5527)
    U=[[rand.randrange(1<<16) for _ in range(18)] for _ in range(18)]
    F=[rand.randrange(1<<16)*((1<<24)+1) for _ in range(7)]
    V=[[U[a][g]+(U[8-a+g][g]<<24) for g in range(8)] for a in range(8)]
    pc=[m.bit_count() for m in range(1<<16)]
    P=[(m,list(idx(m))) for m in range(1<<16) if pc[m]==8]
    bits=(1<<31)-1
    flat=[]
    for i,m in enumerate(R):
        X=[W(6)[j] for j in idx(m)]
        Z=[tuple(3*j+w[j] for j in range(6)) for w in X]
        z=[sum(1<<k for k,v in enumerate(Z) if u in v) for u in range(18)]
        f=[pc[a] for a in z]
        fs=[V[a] for a in f]
        dist=[[F[sum(a!=b for a,b in zip(x,y))] for y in X] for x in X]
        left=[[sum(row[j] for j in idx(t)) for t in range(256)] for row in dist]
        right=[[sum(row[j+8] for j in idx(t)) for t in range(256)] for row in dist]
        for mask,pos in P:
            g=[pc[mask&r] for r in z]
            if 0 in g or any(a==b for a,b in zip(f,g)):continue
            t=[a[b] for a,b in zip(fs,g)]
            u=v=0
            for j in pos:
                a,b,c,d,e,h=Z[j]
                m0=t[a]+t[b]+t[c]+t[d]+t[e]+t[h]+left[j][mask&255]+right[j][mask>>8]
                u+=(m0&0xffffff)**3
                v+=(m0>>24)**3
            u&=bits;v&=bits
            flat.append((min(u,v)<<59)|(max(u,v)<<28)|((u>v)<<27)|(i<<16)|mask)
        if i%100==0:log("scalar subset",i,len(flat))
    out["balanced_subsets"]=len(flat)
    flat.sort()
    T=[]
    j=0
    while j<len(flat):
        z=flat[j]>>28
        k=j+1
        while k<len(flat) and flat[k]>>28==z:k+=1
        if ((flat[j]^flat[k-1])&(1<<27)) or (z>>31)==(z&bits):
            for a in flat[j:k]:
                u,v=z>>31,z&bits
                if a&(1<<27):u,v=v,u
                T.append((u,v,a&((1<<27)-1)))
        j=k
    return T

def filter_balanced(R16):
    if np is None or not hasattr(np.random,'default_rng') or '--scalar' in sys.argv:return fingerprint_std(R16)
    rng=np.random.default_rng(5501)
    M=np.arange(1<<16,dtype=np.uint32)
    mpc=np.array([x.bit_count() for x in M],np.int8)
    ms=M[mpc==8]
    B=((ms[:,None]>>np.arange(16))&1).astype('int8')
    Xu=rng.integers(0,2**31,(17,17),dtype=np.uint64)
    Xv=rng.integers(0,2**31,(7,),dtype=np.uint64)
    def finger(R):
        T=[]
        for i,m in enumerate(R):
            X=np.array([W(6)[j] for j in idx(m)],dtype=np.int8)
            Z=(X[:,:,None]==np.arange(3)).reshape(16,18).astype('int8')
            f=Z.sum(axis=0)
            z=(2**np.arange(16))@Z
            G=mpc[ms[:,None]&z]
            valid=np.all((G>=1)&(G<f),axis=1)
            g=G[valid]
            a=B[valid].astype(np.uint64)
            ff=8-f+g

    
            D=(X[:,None,:]!=X[None,:,:]).sum(axis=2)
            F=a@Xv[D]
            ext=(3*np.arange(6)+X).ravel()
            def calc(t):
                P=(t[:,ext].reshape(-1,16,6).sum(axis=2)+F)
                assert P.dtype==a.dtype==np.dtype('uint64')
                return ((P*P*P)*a).sum(axis=1,dtype=np.uint64)
            fi=calc(Xu[f,g]);fo=calc(Xu[ff,g])
            packed=np.stack([fi,fo,((i<<16)+ms[valid]).astype(np.uint64)],axis=1)
            assert packed.dtype==np.dtype('uint64')
            T.append(packed)
            if i%100==0:log("finger",i,len(a))
        return np.concatenate(T)
    def classify(T):
        fwd,back,num=T.T
        I=np.argsort(fwd);J=np.argsort(back)
        I=I[np.isin(fwd[I],back)]
        J=J[np.isin(back[J],fwd[I])]
        a=np.unique(fwd[I],return_counts=True)
        b=np.unique(back[J],return_counts=True)
        assert np.array_equal(a[0],b[0])
        log('hit',len(T),len(I),len(J),len(a[0]),a[1].max(),b[1].max(),a[1]@b[1])
        out['balanced_subsets']=len(T)
        return T[I]

    return classify(finger(R16))
def collectC(TT):
    D=defaultdict(list)
    for f,g,k in TT:D[int(g),int(f)].append(int(k))
    def split(k):
        x=R16[k>>16];V=[W(6)[i] for i in idx(x)]
        return x,V,[w for i,w in enumerate(V) if k>>i&1]
    S=set()
    perm=list(permutations(range(6)))
    for m,(f,g,k) in enumerate(TT):
        x,X,XX=split(int(k))
        for l in D[int(f),int(g)]:
            y,Y,YY=split(l)
            # Match one anchor and relative displacement multisets along each axis.
            for p in XX:
                for e in (1,2):
                    q=YY[0]
                    h=(sum(p)-e*sum(q))%3
                    if h==0:continue
                    def cols(A,p,e=1):
                        return [[sum((e*(v[i]-p[i]))%3==j for v in A) for j in range(3)] for i in range(6)]
                    u=cols(XX,p);v=cols(YY,q,e)
                    if sorted(u)!=sorted(v):continue
                    for s in perm:
                        if not all(u[i]==v[j] for i,j in enumerate(s)):continue
                        def tr(w):
                            return tuple((p[i]+e*(w[j]-q[j]))%3 for i,j in enumerate(s))
                        if any(tr(w) not in XX for w in YY):continue
                        Y2=sum(1<<W(6).index(tr(w)) for w in Y)
                        assert (x&Y2).bit_count()==8
                        t=lift(x,Y2,h)
                        check(t,7,24)
                        S.add(t)
    return canonicalize(S,7)
TT=filter_balanced(R16)
assert out['balanced_subsets']==6991502
NC=collectC(TT)
R7=sorted(canonicalize(NA|NB|NC,7))
assert [len(NA),len(NB),len(NC),len(R7)]==[2,1,2,5]
out["rank7_reps"]=[[''.join(map(str,W(7)[i])) for i in idx(x)] for x in R7]
out["rank7_profiles"]=[rop(x,7)[0] for x in R7]

def prep(v,j,a):
    X=[]
    for i,w in enumerate(v):
        if w[j]!=a:
            r=list(w[:j]+w[j+1:]);r[0]=(r[0]+a)%3
            X.append((i,tuple(r),(w[j]-a)%3))
    best=None;inv=[]
    U=[w for i,w,t in X]
    assert len(set(U))==len(U)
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
                if key==best:inv.append((tuple(u for r,u,t in values),tuple((e*t)%3 for r,u,t in values),e))
    return best,inv
R7w=[[W(7)[i] for i in idx(m)] for m in R7]
def masks(R7w):
    D=defaultdict(set)
    K={}
    for i,V in enumerate(R7w):
        for j,a in product(range(7),range(3)):
            key,inv=prep(V,j,a)
            K[i,j,a]=(key,inv[0])
            D[key].update(mask for x,mask,e in inv)
    log('D',len(D),Counter((len(k),len(v)) for k,v in D.items()))
    L=defaultdict(list)
    for (i,j,a),(key,(order,_,e)) in K.items():
        S=sum(1<<r for r in order)
        L[i,j].append((S,{sum(1<<r for r,t in zip(order,mask) if e*t%3==1) for mask in D[key]}))
    return L

L=masks(R7w)
tries=0
for i,V in enumerate(R7w):
    for j,k in combinations(range(7),2):
        for s,X in L[i,j]:
            for t,Y in L[i,k]:
                for x in X:
                    for y in Y:
                        assert ((x^y)&s&t)!=0
                        tries+=1
out['overlap_conflicts']=tries
witness="10000001 20012120 20021210 10102201 20120021 20200112 20211002 20222221 21012212 11021122 21100220 21111112 21122000 21201011 21210101 11222222 22000000 22011221 22022111 22102022 12111110 22120202 22201100 12210010 00012211 00110122 00121012 00201220 00210011 00222100 01002010 01010200 01102202 01111021 01120111 01201102 02000212 02012002 02021120 02120020 02202121 02221201".split()
check(sum(1<<int(w,3) for w in witness),8,42)
out['witness']=witness
out['bounds']=[38,42]

# Bounding how many terms can lie on a subcube with t free coordinates.
def capacity(R,d):
    ans=[]
    for t in range(1,d):
        best=0
        for x in R:
            X=[W(d)[i] for i in idx(x)]
            for I in combinations(range(d),d-t):
                best=max(best,max(Counter(tuple(w[j] for j in I) for w in X).values()))
        ans.append(best)
    return ans
cap15=capacity([R15],6)
cap16=capacity(R16,6)
cap24=capacity(R7,7)
assert cap15==[1,1,2,3,5] and cap16==[2,2,3,4,7] and cap24==[1,2,2,3,4,9]
out["capacity"]=[cap15,cap16,cap24]
# Enumerate all counts that could have price <= lambda^k.
lo,hi,q=16871260,16871261,10000000
def phi(x):return x**6-3*x*q**5-18*q**6
assert phi(lo)<0<phi(hi)
M=[1,2,3,6,9,15,24]
def candidates(k,rest,i=0):
    if i==k:
        yield ()
        return
    a=lo**i*q**(k-i)
    for j in range(rest//a+1):
        for tail in candidates(k,rest-a*j,i+1):
            yield (j,)+tail
def screen(k):
    counts=[0]*4;kept=[]
    for U in candidates(k,hi**k):
        counts[0]+=1
        total=sum(U[s]*M[s] for s in range(k))
        traced=2*U[0]+3*sum(U[s]*M[s-1] for s in range(1,k))
        if total<M[k] or traced<3*M[k-1]:continue
        counts[1]+=1
        if total==M[k] and k in (5,6):
            cap=cap15 if k==5 else cap24
            if any(U[s] and M[s]>cap[s] for s in range(k)):continue
        counts[2]+=1
        if k==6 and traced<=50:
            cap=cap15 if traced<=47 else cap16
            if any(U[s] and M[s-1]>cap[s-1] for s in range(1,k)):continue
        counts[3]+=1
        kept.append(U)
    return counts,kept
record=[screen(k) for k in range(1,7)]
assert [u for counts,L in record for u in L]==[(18,3,0,0,0,0)]
out["profile_counts"]=record
w="0001122 0010011 0021101 0100200 0102212 0122121 0210020 0212202 0221010 1011210 1021201 1022022 1101021 1102012 1110102 1202100 1210120 1220211 2002221 2020110 2112000 2121222 2200002 2211111".split()
check(sum(1<<int(t,3) for t in w),7,24)
groups=defaultdict(list)
for t in w:groups[t[1:4]+t[5:]].append(t)
assert Counter(map(len,groups.values()))=={1:18,2:3}
assert all(x[0]!=y[0] and x[4]!=y[4] for g in groups.values() for x,y in combinations(g,2))


# Every optimum expands into 24 words, with three disjoint distance-two pairs.
def pairs(m):
    return [(i,j) for i,j in combinations(idx(m),2) if sum(a!=b for a,b in zip(W(7)[i],W(7)[j]))==2]
def alternatives(i,j):
    V=[k for k,w in enumerate(W(7)) if all(a!=b or a==t for a,b,t in zip(W(7)[i],W(7)[j],w))]
    assert len(V)==9
    return [(1<<k)|(1<<l) for k,l in combinations(V,2) if terms(7)[k]^terms(7)[l]==terms(7)[i]^terms(7)[j]]
def variants(m):
    A=pairs(m);r=m
    for i,j in A:r^=(1<<i)|(1<<j)
    return [r|sum(q) for q in product(*(alternatives(i,j) for i,j in A))]

def marked(m,d,t):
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
                I[(i==t,c[j],c[(j+e)%3],c[(j-e)%3],tuple(sorted(((e*(v[i]-j))%3,sum(a!=b for a,b in zip(w,v)),(e*sum(v))%3) for v in X)))].append(i)
            for p in product(*(permutations(I[s]) for s in sorted(I))):
                order=sum(p,())
                val=sum(1<<sum(((e*(v[j]-w[j])+(h if not i else 0))%3)*weights[i] for i,j in enumerate(order)) for v in X)
                if best is None or val<best:best=val
    return best

normal=set()
cases=0
splits=[]
for m in R7:
    A=pairs(m)
    if not A:continue
    assert len(A)==3 and len(set(sum(A,())))==6
    axes={tuple(j for j in range(7) if W(7)[u][j]!=W(7)[v][j]) for u,v in A}
    assert len(axes)==1
    assert all(len(alternatives(u,v))==3 for u,v in A)
    V=variants(m)
    assert len(set(V))==27
    for x in V:check(x,7,24)
    splits.append(sorted(Counter(canon(x,7) for x in V).values()))
    for t in next(iter(axes)):
        normal.add(min(marked(x,7,t) for x in V))
        cases+=1
assert cases==6 and len(normal)==1 and splits==[[3,6,18]]*3
out.update(marked_output_cases=cases,unique_optimum_orbits=len(normal),expansion_splits=splits)

print(json.dumps(out,indent=2))
