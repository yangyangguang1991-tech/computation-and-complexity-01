"""Brute small periodic words, prime-band allocations, color roles and inverse times."""
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, lcm, prod
from cyclic_clocks import clocks, color, find_time
from cyclic_periods import factors, opposite, solve


@cache
def word_orbits(q,period_bound):
    candidates=[]
    for length in range(q,period_bound+1,q):
        if period_bound%length:
            continue
        for tail in product(range(q),repeat=length-1):
            w=(0,*tail)
            if any(w.count(x)!=length//q for x in range(q)):
                continue
            rotations={w[i:]+w[:i] for i in range(length)}
            if len(rotations)==length and min(rotations)==w:
                candidates.append(w)
    return candidates


@cache
def all_phases_ok(w,z):
    deadline=len(set(w))*len(set(z))
    for offset in range(len(z)):
        if len({(w[t%len(w)],z[(t+offset)%len(z)]) for t in range(deadline)})!=deadline:
            return False
    return True


def compare_small(q,edges):
    bounds=[gcd(*(prod(q[v] for v in e) for e in edges if i in e)) for i in range(len(q))]
    good=set()
    for words in product(*(word_orbits(s,n) for s,n in zip(q,bounds))):
        if all(all_phases_ok(words[i],words[j]) for i,j in edges):
            good.add(tuple(map(len,words)))
    count=0
    for caps in product(*(range(1,s+1) for s in bounds)):
        expected=any(all(a<=b for a,b in zip(W,caps)) for W in good)
        actual=solve({"alphabets":q,"edges":edges,"states":caps})
        assert actual['feasible']==expected,(q,edges,caps)
        count+=1
    return {"alphabets":q,"edges":edges,"state_budgets":count,"feasible_primitive_period_vectors":sorted(good)}


def partitions(r,a):
    def descend(available,groups):
        if len(groups)==r-1:
            yield (*groups,max(available))
            return
        for row in combinations(available,a):
            yield from descend(sorted(set(available).difference(row)),[*groups,max(row)])
    return descend(list(range(1,r*a+1)),[])


def check_bounds():
    packed=0
    for r,a in ((2,1),(3,1),(4,1),(3,2),(4,2),(3,3)):
        for maxima in partitions(r,a):
            assert all(v>=a*j for j,v in enumerate(sorted(maxima),1))
            packed+=1
    perm_cases=0
    for P,S in ((2,3),(4,9),(5,7),(16,3)):
        for r in range(1,8):
            claimed=opposite(P,S,r)
            best=(max(claimed),sum(claimed))
            for orders in permutations(range(1,r+1)):
                vals=[P**i*S**j for i,j in enumerate(orders,1)]
                assert max(vals)>=best[0] and sum(vals)>=best[1]
                assert prod(vals)==(P*S)**(r*(r+1)//2)
                perm_cases+=1
    return packed,perm_cases


def check_roles():
    examples=[(4,[[0,1,2,3]]),(5,[[0,1,2,3],[1,2,3,4]]),
              (5,[[0,1,2,3],[1,2,3,4],[0,1,2,4]])]
    count=0
    costs=dict(A=3,B=3,C=3,D=2)
    for n,edges in examples:
        plans=[role for role in product("ABCD",repeat=n)
               if all(len({role[v] for v in e})==4 for e in edges)]
        for k in product(range(4),repeat=n):
            expected=any(all(costs[c]<=b for c,b in zip(role,k)) for role in plans)
            assert (color(k,edges) is not None)==expected
            count+=1
    return count


def inverse_times():
    words=clocks()
    count=0
    for offsets in ((0,0,0,0),(-3,8,-16,247),(42,6,-29,939),(616,-666,44,9),(1,2,3,4)):
        phases=dict(zip("ABCD",offsets))
        for t in range(1296):
            symbols={c:w[(t+phases[c])%len(w)] for c,w in words.items()}
            assert find_time(words,phases,symbols)==t
            count+=1
    return count


if __name__=='__main__':
    import json
    packing,orderings=check_bounds()
    cases=[([2,2],[[0,1]]),([2,3],[[0,1]]),([2,2,3],[[0,1],[1,2]]),
           ([2,3,2],[[0,1],[1,2],[2,0]]),([2,2,2],[[0,1],[0,2],[1,2]])]
    mixed=[compare_small(q,edges) for q,edges in cases]
    print(json.dumps({"raw_word_checks":mixed,"band_partitions":packing,"two_prime_rank_orders":orderings,
                      "observable_budgets":check_roles(),"inverse_times":inverse_times()},sort_keys=True,indent=2))
