"""Deterministic F4 trace rank certificate. Standard library Python >= 3.10."""
from itertools import combinations, product
from functools import lru_cache, reduce
from operator import xor
import json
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

D={}
for k,t in ((3,3),(4,72),(5,369)):
    S=base3(k)
    assert len(S)==t
    R,H=orbit(3,k,S)
    assert H==S
    D[k]=R,phase2(3,H)
assert step(4,5,3,D)==([],[])
A={6:step(4,6,3,D)}
A[7]=step(4,7,3,D,A[6][0])
B={9:step(5,9,6,A)}
B[10]=step(5,10,6,A,B[9][0])
assert step(6,14,9,B)==([],[])
C={15:step(6,15,9,B)}
assert step(7,23,15,C)==([],[])
assert counts["d4_k6"]==[9,1080] and counts["d4_k7"]==[72,27675]
assert counts["d5_k9"]==[2,675] and counts["d5_k10"]==[114,551610]
assert counts["d6_k15"]==[1,14580]
dist={}
for y in C[15][1]:
    z=(C[15][0][0]^y).bit_count()
    dist[z]=dist.get(z,0)+1
assert min(dist)==18
literal="0001122 0010011 0021101 0100200 0102212 0122121 0210020 0212202 0221010 1011210 1021201 1022022 1101021 1102012 1110102 1202100 1210120 1220211 2002221 2020110 2112000 2121222 2200002 2211111".split()
check(sum(1<<int(w,3) for w in literal),7,24)

# Independent field arithmetic. Codes 0,1,2,3 represent 0,1,w,w+1.
def mul(a,b):
    z=(a if b&1 else 0)^((a<<1) if b&2 else 0)
    return z^7 if z&4 else z
def tr(a):
    return a^mul(a,a)
def f(a,b):
    return tr(mul(a,(1,3,2)[int(b)]))
for X in product(range(4),repeat=7):
    t=sum(all(f(a,b) for a,b in zip(X,w)) for w in literal)%2
    assert t==tr(reduce(mul,X,1))
for X in product(range(4),repeat=6):
    z=0
    for w in literal:
        if all(f(a,b) for a,b in zip(X,w)):
            z^=(1,3,2)[int(w[-1])]
    assert z==reduce(mul,X,1)
# Use the first coordinate as output. Leave the fifth as a free input.
groups={}
for w in literal:
    groups.setdefault(w[1:4]+w[5:],[]).append(w)
assert sorted(map(len,groups.values()))==[1]*18+[2]*3
for pair in groups.values():
    if len(pair)==2:
        vals={reduce(xor,((1,3,2)[int(w[0])] for w in pair if f(a,w[4])),0)
              for a in range(4)}
        assert len(vals)==4
for X in product(range(4),repeat=6):
    z=0
    for w in literal:
        if all(f(a,b) for a,b in zip(X,w[1:])):
            z^=(1,3,2)[int(w[0])]
    assert z==reduce(mul,X,1)
def phi(num,den):
    return num**6-3*num*den**5-18*den**6
assert phi(16871260,10**7)<0<phi(16871261,10**7)
print(json.dumps(dict(status="ok",ranks_2_to_7=[2,3,6,9,15,24],orbit_count_and_total=counts,
                      xor_distance=dist,witness=literal,trace_inputs=4**7,
                      product_inputs=4**6,block_upper=24**(1/6),recursion_upper_interval=[1.6871260,1.6871261],groups=[18,3]),indent=2))
