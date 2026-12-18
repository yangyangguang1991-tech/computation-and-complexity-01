"""Complete two-step stationary support and hard-deadline certificate.

Python 3.10+ standard library. Bit 9*x+3*y+z represents the positive
transition from the history (x,y) to (y,z). Site names can be permuted
independently because all nine output pairs must be observed.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json


def histories(mask):
    return {i: tuple((3*i+z)%9 for z in range(3) if mask & (1 << (3*i+z)))
            for i in range(9) if (mask >> (3*i)) & 7}


def cycles():
    result = []
    for start in range(9):
        path = [start]
        def extend(i, used):
            for z in range(3):
                j = (3*i+z)%9
                if j == start:
                    word = tuple(t%3 for t in path)
                    counts = tuple(word.count(a) for a in range(3))
                    mask = 0
                    for k,x in enumerate(word):
                        mask |= 1 << (9*x+3*word[(k+1)%len(word)]+word[(k+2)%len(word)])
                    result.append((mask,counts,(3*counts[0]-len(word),3*counts[1]-len(word))))
                elif j > start and not used & (1 << j):
                    path.append(j)
                    extend(j,used | (1 << j))
                    path.pop()
        extend(start,1 << start)
    assert len({x[0] for x in result}) == len(result)
    return result


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def minimal_supports():
    all_cycles = cycles()
    bad = [m for m,n,_ in all_cycles if 0 in n]
    good = [(m,d) for m,n,d in all_cycles if 0 not in n]
    balanced = {m for m,d in good if d == (0,0)}
    unbalanced = [(m,d) for m,d in good if d != (0,0)]
    candidates = set(balanced)
    for (m,a),(n,b) in combinations(unbalanced,2):
        if cross(a,b)==0 and a[0]*b[0]+a[1]*b[1]<0:
            candidates.add(m|n)
    for (m,a),(n,b),(k,c) in combinations(unbalanced,3):
        ab,bc,ca = cross(a,b),cross(b,c),cross(c,a)
        if min(ab,bc,ca)>0 or max(ab,bc,ca)<0:
            candidates.add(m|n|k)
    feasible = [m for m in candidates if not any((b&m)==b for b in bad)]
    minimal = []
    for m in sorted(feasible,key=lambda x:(x.bit_count(),x)):
        if not any((a&m)==a for a in minimal):
            minimal.append(m)
    return sorted(minimal),dict(simple_cycles=len(all_cycles),omitting_a_symbol=len(bad),
                                balanced_single_cycles=len(balanced),candidate_unions=len(feasible))


def canonical(mask):
    def renamed(p):
        return sum(1 << (9*p[i//9]+3*p[i//3%3]+p[i%3])
                   for i in range(27) if (mask >> i) & 1)
    return min(renamed(p) for p in permutations(range(3)))


def deadline(first,second):
    a,b = histories(first),histories(second)
    succ = {(i,j):[(x,y) for x in a[i] for y in b[j]] for i in a for j in b}
    maximum = 0
    for target in range(9):
        active = {u for u in succ if 3*(u[0]%3)+u[1]%3 != target}
        visiting = set()
        @lru_cache(None)
        def longest(u):
            if u in visiting:
                return 82  # A directed cycle avoids this target indefinitely.
            visiting.add(u)
            size = 1+max((longest(v) for v in succ[u] if v in active),default=0)
            visiting.remove(u)
            return size
        for u in active:
            size = longest(u)
            if size>=82:
                return None
            maximum = max(maximum,size)
    return maximum+1


def finish_hist(first,second):
    a,b = histories(first),histories(second)
    assert all(len(v)==1 for v in list(a.values())+list(b.values()))
    hist = Counter()
    for start_i in a:
        for start_j in b:
            i,j = start_i,start_j
            seen = set()
            for n in range(1,82):
                seen.add((i%3,j%3))
                if len(seen)==9:
                    hist[n]+=1
                    break
                i,j=a[i][0],b[j][0]
            else:
                raise ValueError("incompatible deterministic rules")
    return dict(sorted(hist.items()))


def verify():
    masks,counts = minimal_supports()
    reps = sorted({canonical(m) for m in masks})
    assert len(masks)==148 and len(reps)==28
    edges = []
    for i,a in enumerate(reps):
        for j in range(i,len(reps)):
            d = deadline(a,reps[j])
            if d is not None:
                edges.append([i,j,d])
    two = [int(i in (3,4,6,7,8,9,12,16,20,21,22,23,26)) for i in range(len(reps))]
    three = two.copy()
    for i in (20,21,22,26):
        three[i]=2
    assert all(i!=j and d>=15 and three[i]!=three[j] for i,j,d in edges)
    assert all(two[i]!=two[j] for i,j,d in edges if d<30)
    lookup = {(i,j):d for i,j,d in edges}
    assert lookup[0,23]==15
    assert [lookup[k] for k in ((15,20),(15,23),(20,23))]==[18,25,30]
    hist = {str(i)+'-'+str(j):finish_hist(reps[i],reps[j])
            for i,j in ((0,23),(15,20),(15,23),(20,23))}
    for a in (0,15,20,23):
        adj = histories(reps[a])
        # Uniform phase over the indicated histories is stationary and fair.
        assert sorted(t[0] for t in adj.values())==sorted(adj)
        assert len({sum(j%3==k for j in adj) for k in range(3)})==1
    assert hist['0-23']=={10:3,11:6,12:9,13:3,14:3,15:3}
    pure = [i for i,m in enumerate(reps) if any(m==c and d==(0,0) for c,n,d in cycles())]
    pure_edges = [(i,j,d) for i,j,d in edges if i in pure and j in pure]
    assert {d for _,_,d in pure_edges}=={18} and all(15 in (i,j) for i,j,_ in pure_edges)
    return dict(counts=counts, minimal_supports=[format(m,'07x') for m in masks],
                representatives=[format(m,'07x') for m in reps], finite_edges=edges,
                deadline_counts=dict(sorted(Counter(d for _,_,d in edges).items())),
                two_coloring_below_30=two, three_coloring_all=three,
                uniform_phase_histograms=hist, balanced_single_orbit_indexes=pure,
                pure_orbit_edges=pure_edges)


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
