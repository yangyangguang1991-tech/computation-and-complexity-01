"""Convert a complete two-axis Pauli readout into one common joint row.

Ordinary entries are "X" or "Z". An integer j is an XZ/ZX readout with
zero-based partner j. {"partner":j,"mode":"same"} is an XX/ZZ readout;
both endpoints must specify the same mode. Input JSON has a settings array.
For at least three sites, the output also gives an A plan using one less row.
"""
from itertools import combinations
import json
from pathlib import Path
import sys

from align_matching_readouts import representatives
from almost_intersecting_projection import disjoint_pairs, project
from concentrate_pauli_readouts import inspect_plan
from pauli_hardware_capacity import capacity as a_capacity, plan as a_plan


def read_cell(value):
    if type(value) is int:
        return value,False
    if isinstance(value,dict) and type(value.get('partner')) is int and value.get('mode') in ('same','opposite'):
        return value['partner'],value['mode']=='same'
    raise ValueError('Expected X, Z, a partner index or a partner/mode object')


def inspect(rows):
    if not rows:
        raise ValueError('At least one row is required')
    n=len(rows[0])
    events=[]
    covered={}
    x=[0]*n
    z=[0]*n
    for c,row in enumerate(rows):
        if len(row)!=n:
            raise ValueError('Rows have inconsistent site counts')
        for u,cell in enumerate(row):
            if cell=='X':
                x[u]|=1<<c
            elif cell=='Z':
                z[u]|=1<<c
            else:
                v,same=read_cell(cell)
                if not 0<=v<n or u==v or read_cell(row[v])!=(u,same):
                    raise ValueError('Invalid paired readout')
                if u<v:
                    events.append((u,v,c,same))
                    covered.setdefault((u,v),set()).add(same)
    if any(not a or not b for a,b in zip(x,z)):
        raise ValueError('Missing single-site word')
    for u,v in combinations(range(n),2):
        kinds=covered.get((u,v),set())
        if True not in kinds and not (x[u]&x[v] and z[u]&z[v]):
            raise ValueError('Missing XX or ZZ')
        if False not in kinds and not (x[u]&z[v] and z[u]&x[v]):
            raise ValueError('Missing XZ or ZX')
    return x,events


def signed_objects(k, ordinary_x, events):
    full=(1<<k)-1
    labels=ordinary_x.copy()
    for u,v,c,same in events:
        labels[u]|=1<<c
        if same:
            labels[v]|=1<<c
    flips=0
    while True:
        changed=False
        for u,v,c,same in events:
            bit=1<<c
            a=labels[u].bit_count()
            b=(full^labels[v] if same else labels[v]).bit_count()
            difference=a-b if labels[u]&bit else b-a
            if difference>=2:
                labels[u]^=bit
                labels[v]^=bit
                flips+=1
                changed=True
        if not changed:
            break
    physical=set(events)
    taken=set()
    matching=[]
    objects=set()
    for u,v in combinations(range(len(labels)),2):
        for same in (False,True):
            a,b=labels[u],(full^labels[v] if same else labels[v])
            if a & ~b and b & ~a:
                continue
            bell=a^b
            assert bell.bit_count()==1 and (u,v,bell.bit_length()-1,same) in physical
            assert u not in taken and v not in taken
            taken.update((u,v))
            matching.append((u,v))
            low=a&b
            objects.update(((low,bell),(full^(low|bell),bell)))
    for i,a in enumerate(labels):
        if i not in taken:
            objects.update(((a,0),(full^a,0)))
    assert sum(1+bool(r) for a,r in objects)==2*len(labels)
    return objects,matching,flips


def center(k,objects):
    d,full=k//2,(1<<k)-1
    for rank in range(d):
        affected={(a,r) for a,r in objects if a.bit_count()==rank}
        if not affected:
            continue
        mirrors={(full^(a|r),r) for a,r in affected}
        assert mirrors<=objects and not affected&mirrors
        reserved={a|r for a,r in affected if r}
        candidates={a:[a|(1<<i) for i in range(k) if not a&(1<<i) and (a|(1<<i)) not in reserved]
                    for a,r in sorted(affected)}
        replacements=reserved|set(representatives(candidates))
        objects=objects-affected-mirrors
        objects.update((v,0) for v in replacements)
        objects.update((full^v,0) for v in replacements)
    family={v for a,r in objects for v in (a,a|r) if v.bit_count()==d}
    assert all(d<=a.bit_count()<=(a|r).bit_count()<=d+1 for a,r in objects)
    return family


def family_rows(k, n, family, supply):
    special=disjoint_pairs(family)
    assert len(special)<=len(supply)
    paired_masks={a for pair in special for a in pair}
    used_sites=set()
    rows=[['Z']*n for _ in range(k)]
    for (a,b),(u,v) in zip(special,supply):
        assert (a|b)==(1<<(k-1))-1
        used_sites.update((u,v))
        for c in range(k-1):
            rows[c][u]=rows[c][v]='X' if a&(1<<c) else 'Z'
        rows[-1][u],rows[-1][v]=v,u
    singles=sorted(set(family)-paired_masks)
    sites=[i for i in range(n) if i not in used_sites]
    assert len(sites)==len(singles)
    for i,mask in zip(sites,singles):
        for c in range(k):
            rows[c][i]='X' if mask&(1<<c) else 'Z'
    inspect(rows)
    return rows


def shorten(aligned):
    flip=[cell=='X' for cell in aligned[0]]
    assert all(cell in ('X','Z') for cell in aligned[0])
    result=[]
    for row in aligned[1:]:
        new=[]
        for i,cell in enumerate(row):
            if type(cell) is int:
                assert flip[i]==flip[cell]
                new.append(cell)
            elif flip[i]:
                new.append('X' if cell=='Z' else 'Z')
            else:
                new.append(cell)
        result.append(new)
    inspect_plan(result)
    return result


def capacity(k,edges):
    if min(k,edges)<0:
        raise ValueError('Counts must be nonnegative')
    if k<=3:
        return (0,0,1,1+int(edges>0))[k]
    return a_capacity(k-1,edges)


def transform(rows):
    x,events=inspect(rows)
    k,n=len(rows),len(x)
    if k<3:
        return {'settings':rows,'shorterA':None,'audit':{'sites':n,'settings':k}}
    audit={'sites':n,'settings':k,'inputJointRows':len({e[2] for e in events})}
    if k%2==0:
        short=a_plan(k-1,n)
        assert all(type(v) is str for row in short for v in row)
        aligned=short+[['Z']*n]
        inspect(aligned)
    else:
        objects,matching,flips=signed_objects(k,x,events)
        family=center(k,objects)
        assert len(family)==n and len(disjoint_pairs(sorted(family)))<=len(matching)
        ready,projection=project(k,family)
        aligned=family_rows(k,n,ready,matching)
        short=shorten(aligned) if n>=3 else None
        audit.update({'flips':flips,'balancingMatching':len(matching),'projection':projection})
    final_events=inspect(aligned)[1]
    assert {(u,v) for u,v,c,s in final_events}<={(u,v) for u,v,c,s in events}
    audit['outputJointRows']=len({c for _,_,c,_ in final_events})
    return {'settings':aligned,'shorterA':short if n>=3 else None,'audit':audit}


if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
    print(json.dumps(transform(data['settings']),indent=2))
