"""binary. Exact rank and Pauli checks. Run python verify_binary_rank.py.
All tests are deterministic, use the standard library, and write JSON to stdout.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial
import json


def add(q,a,b):
    return a ^ b if q == 4 else (a+b) % q


def mul(q,a,b):
    # GF(4)=F2[w]/(w^2+w+1), w encoded as 2
    if q == 4:
        return ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))[a][b]
    return a*b % q


def pivot(x):
    return next((i for i,c in enumerate(x) if c),None)


@lru_cache(maxsize=100000)
def insert(q,b,x):
    """Reduced echelon basis of the span after adding column x."""
    def clear(y,z,i):
        a = y[i] if q == 4 else -y[i]
        return tuple(add(q,u,mul(q,a,v)) for u,v in zip(y,z)) if a else y
    for row in b:
        x = clear(x,row,pivot(row))
    k = pivot(x)
    if k is None:
        return b
    inv = next(a for a in range(1,q) if mul(q,a,x[k]) == 1)
    x = tuple(mul(q,inv,t) for t in x)
    return tuple(sorted([clear(row,x,k) for row in b]+[x],key=pivot))


def projective(q,m):
    return tuple(v for v in product(range(q),repeat=m) if any(v) and v[pivot(v)] == 1)


def subset_hist(q,cols):
    """Count all subsets, including repeated or zero columns as separate indices."""
    n,m = len(cols),len(cols[0])
    hist = [[0]*(m+1) for _ in range(n+1)]
    def visit(start,j,b):
        hist[j][len(b)] += 1
        for i in range(start,n):
            visit(i+1,j+1,insert(q,b,cols[i]))
    visit(0,0,())
    assert all(sum(h) == comb(n,j) for j,h in enumerate(hist))
    return hist


def dual(q,cols):
    n,b = len(cols),()
    for row in zip(*cols):
        b = insert(q,b,row)
    assert len(b) == len(cols[0])
    pivots = {pivot(row) for row in b}
    out = []
    for free in range(n):
        if free in pivots:
            continue
        v = [int(i == free) for i in range(n)]
        for row in b:
            v[pivot(row)] = row[free] if q == 4 else -row[free] % q
        out.append(v)
    return tuple(zip(*out))


def iid_from_subset(hist,horizon):
    """Stirling transform: t! S(j,t) onto sequences on each t-subset."""
    n = len(hist)-1
    onto = [1]+[0]*n
    out = []
    for j in range(horizon+1):
        counts = [sum(h[r]*v for h,v in zip(hist,onto)) for r in range(len(hist[0]))]
        assert sum(counts) == n**j
        out.append([F(v,n**j) for v in counts])
        onto = [0]+[t*(onto[t]+onto[t-1]) for t in range(1,n+1)]
    return out


def iid_profile(q,m,horizon,pg=False):
    """Uniform vectors including zero, or uniform projective points."""
    row = [F(1)]+[F(0)]*m
    out = [row]
    for _ in range(horizon):
        new = [F(0)]*(m+1)
        for r,v in enumerate(row):
            stay = F(q**r-int(pg),q**m-int(pg))
            new[r] += v*stay
            if r < m:
                new[r+1] += v*(1-stay)
        row = new
        out.append(row)
    return out


def pg_wor(q,m,n,a):
    """a independent first draws, then a repeated projective quotient."""
    size = (q**(m-a)-1)//(q-1)
    assert 0 <= a < m <= n and (n-a) % size == 0
    copies = (n-a)//size
    row = [1]+[0]*m
    out = [row]
    for j in range(n):
        new = [0]*(m+1)
        for r,v in enumerate(row):
            if not v:
                continue
            count = 0 if j < a else copies*((q**(r-a)-1)//(q-1)) - (j-a)
            assert 0 <= count <= n-j
            new[r] += v*count
            if r < m:
                new[r+1] += v*(n-j-count)
        assert all(v % (j+1) == 0 for v in new)
        row = [v//(j+1) for v in new]
        out.append(row)
    return out


def et(hist,iid):
    """For iid draws, wait n/(n-j) on average for a new column index."""
    n = len(hist)-1
    assert hist[-1][-1] == 1
    return sum((1-F(row[-1],comb(n,j)))*(F(n,n-j) if iid else 1)
               for j,row in enumerate(hist[:-1]))


def dominates(upper,lower):
    assert len(upper) == len(lower)
    checked = 0
    for u,v in zip(upper,lower):
        assert len(u) == len(v) and sum(u) == sum(v)
        su = sv = 0
        for x,y in zip(u[:0:-1],v[:0:-1]):
            su += x
            sv += y
            assert su >= sv,(u,v)
            checked += 1
    return checked


def pg_mean(q,m):
    return (1-F(1,q**m))*sum(1+F(1,q**k-1) for k in range(1,m+1))


def exhaustive(q,m,n):
    # Individual rescaling and column permutations do not affect ranks.
    pool = ((0,)*m,)+projective(q,m)
    horizon = n+3
    pg = iid_profile(q,m,horizon,pg=True)
    wor = {a:pg_wor(q,m,n,a) for a in range(m)
           if (n-a) % ((q**(m-a)-1)//(q-1)) == 0}
    counts = Counter()
    totals = 0
    for cols in combinations_with_replacement(pool,n):
        hist = subset_hist(q,cols)
        counts["multisets"] += 1
        mult = Counter(cols)
        weight = factorial(n)*(q-1)**(n-mult[pool[0]])
        for v in mult.values():
            weight //= factorial(v)
        totals += weight
        iid = iid_from_subset(hist,horizon)
        counts["iid_tails"] += dominates(pg,iid)
        if hist[-1][-1]:
            counts["full_rank"] += 1
            mean = et(hist,True)
            assert mean >= pg_mean(q,m)
            assert (mean == pg_mean(q,m)) == (all(mult[x] == mult[pool[1]] for x in pool[1:])
                                                and not mult[pool[0]])
        for a,upper in wor.items():
            counts["wor_tails"] += dominates(upper,hist)
            if hist[-1][-1]:
                assert et(hist,False) >= et(upper,False)
                if hist == upper:
                    counts["wor_ties_a"+str(a)] += 1
    assert totals == q**(n*m)
    return dict(q=q,m=m,n=n,horizon=horizon,matrices=totals,
                pg_iid_mean=pg_mean(q,m),prefixes=list(wor),**counts)


def mean_rank(row):
    return sum(r*v for r,v in enumerate(row))


def gamma(q,j,row):
    return sum(v*F(q**r,q**j) for r,v in enumerate(row))


def finite_area(q,m,prof):
    """Sum E[min(m,j)-R_j], 0<=j<infinity. Never truncate the positive tail."""
    before = sum(j-mean_rank(prof[j]) for j in range(m))
    # At time m and after: each unvisited rank s is occupied for a geometric
    # number of steps with expected duration 1/(1-q^(s-m)).
    after = sum(v*sum(F(m-s,1-F(q**s,q**m)) for s in range(r,m))
                for r,v in enumerate(prof[m]))
    assert before+after == sum(F(k,q**k-1) for k in range(1,m+1))
    return before,after


def identities(q,m):
    H = 2*m+7
    p = iid_profile(q,m,H)
    p1 = iid_profile(q,m+1,H)
    g = [gamma(q,j,row) for j,row in enumerate(p)]
    d = [j-mean_rank(row) for j,row in enumerate(p)]
    for j in range(H+1):
        # Row increment versus column increment.
        assert 1-g[j] == d[j]-(j-mean_rank(p1[j]))
        nxt_col = sum(v*F(q**r,q**m) for r,v in enumerate(p[j]))
        if j < H:
            assert d[j+1]-d[j] == nxt_col
        # Independent exact formula: number of rank-r m by j matrices.
        for r,v in enumerate(p[j]):
            count = F(1)
            for i in range(r):
                count *= F((q**m-q**i)*(q**j-q**i),q**r-q**i)
            assert v*q**(m*j) == count
    left,right = finite_area(q,m,p)
    other = sum(finite_area(q,m+1,p1))
    # Sum_{j>=m+1} gamma_m(j), evaluated independently by discounting q^(-j).
    value = [F(0)]*(m+1)
    for r in range(m,-1,-1):
        stay = F(q**r,q**m)
        continuation = 0 if r == m else (1-stay)*value[r+1]/q
        value[r] = (q**r+continuation)/(1-stay/q)
    high = sum(v*a for v,a in zip(p[m+1],value))/q**(m+1)
    balance = sum(1-x for x in g[:m+1])-high
    assert balance == left+right-other == -F(m+1,q**(m+1)-1)
    return dict(q=q,m=m,horizon=H,area_before_m=left,area_from_m=right,
                area=left+right,gamma_above_m=high,signed_deficit=balance)


def pauli(m,n):
    """Direct X/Y/Z masks from every ternary matrix, including rank-deficient ones."""
    total = [0]*(n+1)
    count = 0
    for cols in product(tuple(product(range(3),repeat=m)),repeat=n):
        count += 1
        words = {tuple(sum(a*b for a,b in zip(u,v)) % 3 for v in cols)
                 for u in product(range(3),repeat=m)}
        hist = subset_hist(3,cols)
        hits = [0]*(n+1)
        for mask in range(1 << n):
            ix = tuple(i for i in range(n) if (mask >> i)&1)
            hits[len(ix)] += len({tuple(x[i] for i in ix) for x in words})
        for j,row in enumerate(hist):
            assert hits[j] == sum(v*3**r for r,v in enumerate(row))
            total[j] += hits[j]
    assert count == 3**(m*n)
    prof = iid_profile(3,m,n)
    layers = [gamma(3,j,row) for j,row in enumerate(prof)]
    for j,x in enumerate(layers):
        assert total[j] == x*count*comb(n,j)*3**j
    mean = F(sum(total),count*4**n)
    assert mean == sum(comb(n,j)*3**j*x for j,x in enumerate(layers))/4**n
    return dict(m=m,n=n,matrices=count,layers=layers,
                including_identity=mean,excluding_identity=(mean*4**n-1)/(4**n-1))


def example(name,q,cols,a):
    n,m = len(cols),len(cols[0])
    hist = subset_hist(q,cols)
    assert hist == pg_wor(q,m,n,a)
    # Directly construct a parity check matrix and enumerate its subset ranks.
    dh = subset_hist(q,dual(q,cols))
    for j,row in enumerate(hist):
        predicted = [0]*(n-m+1)
        for r,count in enumerate(row):
            if count:
                t = n-m-j+r
                assert 0 <= t <= n-m
                predicted[t] += count
        assert predicted == dh[n-j]
    d = n-max(j for j,row in enumerate(hist) if sum(row[:-1]))
    if a == 0:
        assert et(hist,True) == pg_mean(q,m)
    return dict(code=name,q=q,n=n,m=m,d=d,a=a,subsets=2**n,
                iid_mean=et(hist,True),wor_mean=et(hist,False),
                dual_iid_mean=et(dh,True),dual_wor_mean=et(dh,False),
                full_rank_subsets=[row[-1] for row in hist])


def golay(shorten):
    # [I_6 | A], A the Paley conference matrix of order six. Shorten on I_6.
    def entry(i,j):
        if i == j:
            return 0
        return 1 if min(i,j) == 0 or (i-j)%5 in (1,4) else 2
    G = [tuple(int(i == j) for j in range(shorten,6))+
         tuple(entry(i,j) for j in range(6)) for i in range(shorten,6)]
    return tuple(zip(*G))


def ovoid4():
    # Elliptic quadric: (1,x,y,x^2+xy+w y^2) and (0,0,0,1).
    def form(x,y):
        return mul(4,x,x)^mul(4,x,y)^mul(4,2,mul(4,y,y))
    return tuple((1,x,y,form(x,y)) for x,y in product(range(4),repeat=2))+((0,0,0,1),)


def examples():
    cases = [
        ("binary simplex",2,projective(2,3),0,4),
        ("repeated ternary simplex",3,2*projective(3,2),0,6),
        ("RM(1,3)",2,tuple((1,)+x for x in product(range(2),repeat=3)),2,4),
        ("RM(1,4)",2,tuple((1,)+x for x in product(range(2),repeat=4)),1,8),
        ("quaternary ovoid",4,ovoid4(),2,12),
        ("ternary ovoid",3,golay(2),2,6),
        ("shortened extended ternary Golay",3,golay(1),3,6),
        ("extended ternary Golay",3,golay(0),4,6)]
    out = []
    for name,q,cols,a,d in cases:
        result = example(name,q,cols,a)
        assert result["d"] == d
        out.append(result)
    return out


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    checks = {
        "arithmetic":"exact fractions",
        "parameters":"m rows, n columns, a initial independent draws, wor without replacement",
        "exhaustive":[exhaustive(*p) for p in ((2,2,6),(2,3,7),(3,2,8),(4,2,5))],
        "examples":examples(),
        "pauli":[pauli(m,4) for m in (0,1,2)],
        "finite_m":[identities(q,m) for q in (2,3,4,5) for m in (0,1,2,3,4,8,16)]
    }
    print(json.dumps(checks,indent=2,default=str))


if __name__ == "__main__":
    main()

