"""Verify both Bell modes via binary Pauli spans, including raw small schedules."""
from itertools import combinations, combinations_with_replacement
import json
import random

from almost_intersecting_projection import project,disjoint_pairs,maximum_family_size
from pauli_hardware_capacity import plan, product_capacity
from symmetric_pauli_readouts import read_cell, transform
from verify_pauli_concentration import includes_all as covers_a, matchings_complete


def words(n):
    xs=[1<<i for i in range(n)]
    zs=[x<<n for x in xs]
    return xs+zs+[a^b for i,j in combinations(range(n),2)
                  for a in (xs[i],zs[i]) for b in (xs[j],zs[j])]


def row_span(row,targets):
    n=len(row)
    generators=[]
    for i,cell in enumerate(row):
        if cell=='X':
            generators.append(1<<i)
        elif cell=='Z':
            generators.append(1<<(n+i))
        else:
            j,same=read_cell(cell)
            if i<j:
                u,v=1<<i,1<<j
                gen=(u|v,(u|v)<<n) if same else (u|(v<<n),v|(u<<n))
                generators.extend(gen)
    basis={}
    for vector in generators:
        while vector.bit_length() in basis:
            vector^=basis[vector.bit_length()]
        assert vector
        basis[vector.bit_length()]=vector
    assert len(basis)==n
    mask=0
    for t,vector in enumerate(targets):
        while vector.bit_length() in basis:
            vector^=basis[vector.bit_length()]
        if not vector:
            mask|=1<<t
    return mask


def all_words(rows):
    targets=words(len(rows[0]))
    bitset=0
    for row in rows:
        bitset|=row_span(row,targets)
    return bitset==(1<<len(targets))-1


def verify_case(rows):
    assert all_words(rows)
    result=transform(rows)
    aligned=result['settings']
    assert all_words(aligned)
    if len(rows[0])>=3:
        assert len(result['shorterA'])==len(rows)-1 and covers_a(result['shorterA'])
    return result['audit']


def possible_rows(n):
    def make(row):
        if None not in row:
            yield row.copy()
            return
        i=row.index(None)
        for s in ('X','Z'):
            row[i]=s
            yield from make(row)
        for j in range(i+1,n):
            if row[j] is None:
                for same in (False,True):
                    row[i]={'partner':j,'mode':'same'} if same else j
                    row[j]={'partner':i,'mode':'same'} if same else i
                    yield from make(row)
                row[j]=None
        row[i]=None
    return list(make([None]*n))


def exhaustive():
    output=[]
    for n in range(1,5):
        rows=possible_rows(n)
        targets=words(n)
        masks=[row_span(r,targets) for r in rows]
        all_mask=(1<<len(targets))-1
        visited=good=shortened=0
        top=4 if n==4 else 5
        for k in range(1,top+1):
            for selection in combinations_with_replacement(range(len(rows)),k):
                visited+=1
                acc=0
                for j in selection:
                    acc|=masks[j]
                if acc==all_mask:
                    verify_case([rows[j] for j in selection])
                    good+=1
                    shortened+=n>=3
        output.append({'sites':n,'maxRows':top,'rowCatalogue':len(rows),'visited':visited,
                       'covering':good,'shorterARechecked':shortened})
    return output


def flip_columns(rows, flip):
    result=[]
    for row in rows:
        copy=[]
        for i,cell in enumerate(row):
            if cell in ('X','Z'):
                copy.append(cell if not flip[i] else ('Z' if cell=='X' else 'X'))
            else:
                j,same=read_cell(cell)
                same^=flip[i]^flip[j]
                copy.append({'partner':j,'mode':'same'} if same else j)
        result.append(copy)
    return result


def checks():
    small=exhaustive()
    all_small_proj=0
    for width in (3,5):
        polys=[x for x in range(1<<width) if x.bit_count()==width//2]
        for choice in range(1<<len(polys)):
            family=[v for i,v in enumerate(polys) if choice>>i&1]
            try:
                disjoint_pairs(family)
            except ValueError:
                continue
            project(width,family)
            all_small_proj+=1
    rng=random.Random(270827)
    projected=eliminations=swaps=multiple=0
    for trial in range(220):
        if trial%3:
            k=rng.choice((4,6,8))
            n=rng.randrange(max(3,product_capacity(k)-4), {4:7,6:21,8:71}[k])
            rows=plan(k,n)+[['Z']*n]
        else:
            n=rng.randrange(3,11)
            base=matchings_complete(n)
            other=[[{'partner':v,'mode':'same'} if type(v) is int else v for v in row] for row in base]
            rows=base+other+[['X']*n,['Z']*n,['X']*n]
        rows=flip_columns(rows,[rng.choice((False,True)) for _ in range(n)])
        rng.shuffle(rows)
        audit=verify_case(rows)
        projected+=audit.get('projection',{}).get('kernelDimension',0)>0
        swaps+=audit.get('flips',0)>0
        multiple+=audit.get('inputJointRows',0)>1
        projection=audit.get('projection')
        if projection and projection['originalPairs']>projection['alignedPairs']: eliminations+=1
    assert swaps and multiple and projected
    outside=0
    for width in range(1,8):
        for rank in range(1,width+1):
            subsets=[s for s in range(1<<width) if s.bit_count()==rank]
            if len(subsets)>21:
                continue
            ceiling=len(subsets)//2
            maxima=[0]*(ceiling+1)
            neighbors=[sum(1<<j for j,b in enumerate(subsets) if not a&b) for a in subsets]
            def visit(start,chosen,matched,size,edges):
                maxima[edges]=max(maxima[edges],size)
                for j in range(start,len(subsets)):
                    hits=neighbors[j]&chosen
                    if hits.bit_count()>1 or hits&matched:
                        continue
                    bit=1<<j
                    visit(j+1,chosen|bit,matched|(hits|bit if hits else 0),size+1,edges+int(bool(hits)))
            visit(0,0,0,0,0)
            for m in range(ceiling+1):
                assert max(maxima[:m+1])==maximum_family_size(width,rank,m)
                outside+=1
    return {'status':'PASS','physicalExhaustive':small,'allSmallProjected':all_small_proj,
            'seed':270827,'largerPhysicalPlans':220,'nonzeroKernel':projected,
            'usedBalancingFlips':swaps,'multipleJointRows':multiple,'pairsLostInProjection':eliminations,
            'smallGroundAndBudgetChecks':outside}


if __name__=='__main__':
    print(json.dumps(checks(),indent=2))
