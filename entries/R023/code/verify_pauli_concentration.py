"""Independent symplectic coverage tests for the physical concentration algorithm."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb
import random

from concentrate_pauli_readouts import concentrate


def terms(n):
    x = [1 << i for i in range(n)]
    z = [b << n for b in x]
    words = x + z
    for i,j in combinations(range(n),2):
        words.extend((x[i]^x[j],x[i]^z[j],z[i]^x[j]))
    return words


def read_mask(row, words):
    n = len(row)
    basis = {}
    for i,cell in enumerate(row):
        if cell == 'X':
            g = 1 << i
        elif cell == 'Z':
            g = 1 << (i+n)
        else:
            # Each endpoint yields one generator, X at that endpoint and Z at its partner.
            g = (1 << i) | (1 << (n+cell))
        while g and g.bit_length() in basis:
            g ^= basis[g.bit_length()]
        assert g
        basis[g.bit_length()] = g
    covered = 0
    for j,w in enumerate(words):
        while w and w.bit_length() in basis:
            w ^= basis[w.bit_length()]
        if w == 0:
            covered |= 1 << j
    return covered


def includes_all(rows):
    words = terms(len(rows[0]))
    mask = 0
    for row in rows:
        mask |= read_mask(row,words)
    return mask == (1 << len(words))-1


def possible_rows(n):
    def put(row):
        if None not in row:
            yield tuple(row)
            return
        i = row.index(None)
        for axis in ('X','Z'):
            row[i] = axis
            yield from put(row)
        for j in range(i+1,n):
            if row[j] is None:
                row[i],row[j] = j,i
                yield from put(row)
                row[j] = None
        row[i] = None
    return list(put([None]*n))


def verify_output(rows, target=None):
    assert includes_all(rows)
    output = concentrate(rows,target)
    final = output['settings']
    assert len(final) == len(rows) and len(final[0]) == len(rows[0])
    assert includes_all(final)
    supply = {(i,v) for row in rows for i,v in enumerate(row) if type(v) is int and i<v}
    for c,row in enumerate(final):
        for i,v in enumerate(row):
            if type(v) is int:
                assert row[v] == i and tuple(sorted([i,v])) in supply
                assert c == (len(rows)-1 if target is None else target-1)
    return output['audit']


def exhaustive():
    results = []
    for n in range(1,5):
        rows = possible_rows(n)
        words = terms(n)
        masks = [read_mask(row,words) for row in rows]
        target = (1 << len(words))-1
        visited = feasible = mixed = 0
        for k in range(1,5):
            for choice in combinations_with_replacement(range(len(rows)),k):
                visited += 1
                mask = 0
                for i in choice:
                    mask |= masks[i]
                if mask != target:
                    continue
                plan = [rows[i] for i in choice]
                audit = verify_output(plan,1+feasible%k)
                feasible += 1
                mixed += audit['oldJointRows'] > 1
        assert visited == sum(comb(len(rows)+k-1,k) for k in range(1,5))
        results.append({'sites':n,'possibleSettings':len(rows),'multisets':visited,
                        'coveringPlans':feasible,'coveringWithMultipleJointRows':mixed})
    return results


def matchings_complete(n):
    rotating = list(range(n)) + ([None] if n%2 else [])
    result = []
    for c in range(len(rotating)-1):
        row = ['X' if c%2 else 'Z']*n
        for a,b in zip(rotating, reversed(rotating)):
            if a is not None and b is not None:
                row[a],row[b] = b,a
        result.append(row)
        rotating = [rotating[0],rotating[-1],*rotating[1:-1]]
    return result


def clique_case(n):
    return matchings_complete(n) + [['X']*n,['Z']*n]


def two_cliques():
    local = matchings_complete(4)
    return ([row+['Z']*4 for row in local] +
            [['Z']*4+[v+4 for v in row] for row in local] +
            [['X']*4+['Z']*4,['Z']*4+['X']*4,['X']*8,['Z']*8])


def bowtie():
    # Under the first four rows the four pairs of nonadjacent leaves have
    # both directed ordinary disagreements. Two further rows pair the rims.
    rows = []
    for j in range(4):
        row = ['Z']*5
        row[0],row[j+1] = j+1,0
        row[(j^1)+1] = 'X'
        rows.append(row)
    rows.extend([['Z',2,1,'Z','Z'],['Z','Z','Z',4,3],['X']*5,['Z']*5])
    return rows


def colex(m):
    triples = [31^x for x in range(32) if x.bit_count()==2][:m]
    high = [x for x in range(64) if x.bit_count()==4 and all(x&a != a for a in triples)]
    columns = [x for a in triples for x in (a,a)] + high
    return [[i^1 if c==5 and i<2*m else ('X' if x&(1<<c) else 'Z')
             for i,x in enumerate(columns)] for c in range(6)]


def stable_orientations(rows):
    n = len(rows[0])
    initial = [sum(1<<c for c,row in enumerate(rows) if row[i]=='X') for i in range(n)]
    edges = [(i,j,c) for c,row in enumerate(rows) for i,j in enumerate(row) if type(j) is int and i<j]
    terminal = Counter()
    for direction in product((0,1),repeat=len(edges)):
        labels = initial.copy()
        recipients = []
        for (i,j,c),d in zip(edges,direction):
            head,tail = (i,j) if d else (j,i)
            labels[head] |= 1<<c
            recipients.append((head,tail,c))
        if any(labels[h].bit_count()>labels[t].bit_count()+1 for h,t,c in recipients):
            continue
        pairs = [(i,j) for i,j in combinations(range(n),2)
                 if (labels[i]&labels[j]) in (labels[i],labels[j])]
        assert len({v for edge in pairs for v in edge}) == 2*len(pairs)
        for i,j in pairs:
            diff = labels[i]^labels[j]
            assert diff.bit_count()==1 and (i,j,diff.bit_length()-1) in edges
        terminal[len(pairs)] += 1
    assert terminal
    return {'orientations':1<<len(edges),'locallyOptimalByMatchingSize':dict(sorted(terminal.items()))}


def checks():
    small = exhaustive()
    special = {'overlappingTriangles':bowtie(),'twoCliques':two_cliques(),
               'clique4':clique_case(4),'clique5':clique_case(5),
               'repeatedTriangle':clique_case(3)+matchings_complete(3)}
    detail = {}
    for name,rows in special.items():
        audit = verify_output(rows,2)
        detail[name] = {'orientations':stable_orientations(rows),'algorithm':audit}
    saturation = verify_output(colex(10),2)
    assert len(saturation['remainingPhysicalEdges'])==10
    rng = random.Random(250825)
    multiple = flips = actual = 0
    for trial in range(200):
        if trial < 110:
            rows = colex(trial%11)
        elif trial < 170:
            rows = clique_case(3+trial%8)
        else:
            rows = [list(row) for row in list(special.values())[trial%len(special)]]
        n = len(rows[0])
        rows = [list(row) for row in rows]
        for _ in range(rng.randrange(4)):
            pair = rng.sample(range(n),2)
            row = [rng.choice(('X','Z')) for _ in range(n)]
            u,v = pair
            row[u],row[v] = v,u
            rows.append(row)
        rng.shuffle(rows)
        perm = rng.sample(range(n),n)
        relabeled = [[row[i] if type(row[i]) is str else perm.index(row[i]) for i in perm] for row in rows]
        audit = verify_output(relabeled,rng.randrange(1,len(rows)+1))
        multiple += audit['oldJointRows']>1
        flips += audit['balancingFlips']>0
        actual += audit['outputJointRows']>0
    assert multiple and flips and actual
    return {'status':'PASS','exhaustiveUpToFourRows':small,'structured':detail,
            'saturation20sites':saturation,'seededTrials':200,'seed':250825,
            'seededInputsWithMultipleJointRows':multiple,'seededWithFlips':flips,
            'seededOutputsWithJointRow':actual}


if __name__=='__main__':
    print(json.dumps(checks(),indent=2))
