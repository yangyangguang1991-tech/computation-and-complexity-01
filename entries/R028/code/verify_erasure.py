"""Reproduce erasure with Python 3.10+ standard-library integer arithmetic."""
from itertools import combinations, product
from math import comb, isqrt
import json


def populations(total, bins):
    if bins == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in populations(total-first, bins-1):
            yield (first,) + rest


def direct_pairs(counts):
    loads = [0] * len(counts)
    for a, n in enumerate(counts):
        loads[0] += n*(n-1)//2
        for b in range(a):
            loads[a ^ b] += n*counts[b]
    return loads


def predicted(m, q):
    if q == 1:
        return True
    s = isqrt(m)
    if s*s != m:
        return False
    if m % 2 == 0:
        return s % q == 0
    return (s-1) % q == 0 or (s+1) % q == 0


def explicit_counts(m, q):
    s = isqrt(m)
    z = s if (m-s) % q == 0 else -s
    each = (m-z)//q
    return (each+z,) + (each,)*(q-1)


def direct_sectors(counts):
    labels = [a for a, n in enumerate(counts) for _ in range(n)]
    m = len(labels)
    tags = [0] * (1 << m)
    loads = [[0]*len(counts) for _ in range(m+1)]
    loads[0][0] = 1
    for mask in range(1, 1 << m):
        previous = mask & (mask-1)
        tags[mask] = tags[previous] ^ labels[(mask ^ previous).bit_length()-1]
        loads[mask.bit_count()][tags[mask]] += 1
    return loads


def signed_coefficient(m, degree, bias):
    positive, negative = (m+bias)//2, (m-bias)//2
    return sum((-1)**j * comb(negative, j) * comb(positive, degree-j)
               for j in range(max(0, degree-positive), min(negative,degree)+1))


def compare_sectors(counts):
    q = len(counts)
    m = sum(counts)
    s = isqrt(m)
    all_loads = direct_sectors(counts)
    for degree, loads in enumerate(all_loads):
        coefficient = signed_coefficient(m, degree, s)
        total = comb(m, degree)
        for a, value in enumerate(loads):
            if degree % 2 == 0:
                assert q*value == total + (q-1 if a==0 else -1)*coefficient
            else:
                assert q*s*value == s*total + (q*counts[a]-m)*coefficient
    return 1 << m


def balanced_counts_audit():
    tried = instances = sectors = schedules = 0
    examples = {}
    sizes16 = set()
    for q, last in ((1,18), (2,24), (4,20), (8,16), (16,5)):
        for m in range(2,last+1):
            instances += 1
            target, remainder = divmod(comb(m,2),q)
            valid = []
            for counts in populations(m,q):
                tried += 1
                # The zero bin is determined just by equal labels.
                if remainder or sum(n*(n-1)//2 for n in counts) != target:
                    continue
                if all(v == target for v in direct_pairs(counts)):
                    valid.append(counts)
            assert bool(valid) == predicted(m,q), (m,q)
            if q>1 and valid:
                assert explicit_counts(m,q) in valid
                if m<=16:
                    for counts in valid:
                        sectors += compare_sectors(counts)
                        schedules += 1
            if (m,q) in ((4,2),(9,4),(16,4),(16,8)):
                examples[f'{m}/{q}'] = {'population_vectors': len(valid), 'per_node_if_feasible': target}
            if (m,q)==(16,4):
                sizes16 = {tuple(sorted(v)) for v in valid}
    for m,q in ((49,8),(64,8),(81,8),(225,16),(256,16)):
        assert predicted(m,q)
        counts = explicit_counts(m,q)
        assert min(counts)>=0 and len(set(direct_pairs(counts)))==1
    return ({'parameter_pairs':instances, 'population_vectors':tried, 'examples':examples,
             'sector_labelings':schedules,'direct_subset_xors':sectors},sizes16)


def tree_optimum(parents, limits):
    children = [[] for _ in parents]
    for i in range(1,len(parents)):
        children[parents[i]].append(i)
    colors = range(len(limits))

    def visit(node):
        table = {}
        for a in colors:
            count = tuple(int(i==a) for i in colors)
            table[(a,count)] = 0
        for child in children[node]:
            branch = visit(child)
            merged = {}
            for (a, count), cost in table.items():
                for (b, more), subcost in branch.items():
                    both = tuple(x+y for x,y in zip(count,more))
                    if any(x>y for x,y in zip(both,limits)):
                        continue
                    key = (a,both)
                    value = cost+subcost+int(a!=b)
                    if value < merged.get(key,len(parents)):
                        merged[key] = value
            table = merged
        return table

    return min(cost for (_, c),cost in visit(0).items() if c==limits)


def clique_size(adj):
    best = 0

    def expand(vertices, used):
        nonlocal best
        if used > best:
            best = used
        # Color the candidate set greedily. A clique uses at most one vertex
        # per color, giving an upper bound for each initial segment below.
        remaining = vertices
        order = []
        color = 0
        while remaining:
            color += 1
            available = remaining
            while available:
                bit = available & -available
                i = bit.bit_length()-1
                order.append((i,color))
                remaining ^= bit
                available = (available ^ bit) & ~adj[i]
        for i,bound in reversed(order):
            if used+bound<=best:
                return
            expand(vertices & adj[i],used+1)
            vertices ^= 1<<i

    expand((1 << len(adj))-1,0)
    return best


def covering_checks():
    results = []
    checked = 0
    for n, multiplicity in ((4,1),(5,1),(6,1),(8,2),(9,2)):
        mask = (1 << n)-1
        # Fix the label of the first round separately within each complement pair.
        words = range(1 << (n-1))
        covering = [0]*len(words)
        antipodal = [0]*len(words)
        for i,j in combinations(words,2):
            joints = [(i&j).bit_count(),(i&~j).bit_count(),(~i&j).bit_count(),
                      (mask & ~(i|j)).bit_count()]
            dist = (i ^ j).bit_count()
            cover = min(joints)>=multiplicity
            code = min(dist,n-dist)>=2*multiplicity
            checked += 1
            assert not cover or code
            if i.bit_count()==j.bit_count()==n//2:
                assert cover==code
            for ok,graph in ((cover,covering),(code,antipodal)):
                if ok:
                    graph[i] |= 1<<j
                    graph[j] |= 1<<i
        k = clique_size(covering)
        # The distance-only graph is transitive under common XOR, so fix word 0.
        neighbors = [j for j in words if antipodal[0] & (1<<j)]
        reduced = [sum(1<<k for k,j in enumerate(neighbors) if antipodal[i] & (1<<j))
                   for i in neighbors]
        a = 2*(1+clique_size(reduced))
        assert 2*k<=a and k*(1 << n)*(1+int(n%2==0)) >= comb(n,n//2)*a
        results.append([n,multiplicity,k,a])
    return {'comparisons':checked, 'rows_lambda_columns_antipodal_size':results}


def pauli_tables():
    def anticommute(a,b):
        return ((a>>1)*(b&1) ^ (b>>1)*(a&1)) & 1

    commuting = [row for row in product(range(4),repeat=3)
                 if all(not anticommute(a,b) for a,b in combinations(row,2))]
    one_qubit = {tuple(sum(anticommute(a,b)<<j for j,b in enumerate(col)) for a in row)
                 for row in commuting for col in commuting}
    ranks = [0]*4
    for rows in product(range(8),repeat=3):
        span = {0:0}
        basis = []
        for r in rows:
            if r in span:
                continue
            pos = 1 << len(basis)
            basis.append(r)
            span.update({v^r:coef|pos for v,coef in span.items()})
        r2 = len(basis)
        ranks[r2] += 1
        assert (rows in one_qubit)==(r2<=1)
        z = [sum(((r>>j)&1)<<k for k,r in enumerate(basis)) for j in range(3)]
        for row in rows:
            produced = sum(((span[row]&col).bit_count()%2)<<j for j,col in enumerate(z))
            assert produced==row
    return {'binary_rank_histogram':ranks, 'one_qubit_tables':len(one_qubit)}


def hadamard_schedules():
    certificates = []
    for multiplicity in (1,2,4,8,16,32):
        n = 4*multiplicity
        full = (1<<n)-1
        cols = [sum(((row&col).bit_count()%2)<<row for row in range(n)) for col in range(1,n)]
        for a,b in combinations(cols,2):
            assert [(a&b).bit_count(), (a&~b).bit_count(), (b&~a).bit_count(),
                    (full & ~(a|b)).bit_count()] == [multiplicity]*4
        v = 8*multiplicity+1
        assert (isqrt(v)**2==v)==(multiplicity==1)
        certificates.append([multiplicity,n,len(cols)])
    return certificates


def main():
    balance, patterns = balanced_counts_audit()
    assert patterns=={(1,5,5,5),(3,3,3,7)}
    trees = {'path':[-1]+list(range(15)),'star':[-1]+[0]*15,
             'binary':[-1]+[(v-1)//2 for v in range(1,16)]}
    opt = {name: min(tree_optimum(parent,limit) for limit in patterns)
           for name,parent in trees.items()}
    assert opt['path']==3 and opt['star']==9 and 3<=opt['binary']<=9
    witness = explicit_counts(16,4)
    sectors = direct_sectors(witness)
    print(json.dumps({'balance':balance,'optimal_crossing_tree_edges_m16_q4':opt,
                      'm16_q4_counts':witness, 'quadratic':sectors[2],
                      'quartic':sectors[4], 'covering':covering_checks(),
                      'pauli_tables':pauli_tables(),
                      'sylvester_lambda_rows_columns':hadamard_schedules()},indent=2))


if __name__ == '__main__':
    main()
