"""Check the finite proof inputs and every scale through k=9. Standard library.
An integer is a binary mask in little-endian bit order. Code arrays have no
constant bit. Template columns include the zero form in position zero.
"""
from pathlib import Path
from itertools import combinations
import json
home=Path(__file__).resolve().parent
data=json.loads((home/'bitflip_inputs.json').read_text(encoding='utf8'))

def bits(k):return [1<<i for i in range(k)]
def span(dirs):
    a=[0]
    for x in dirs:a.extend([v^x for v in a])
    return a
def parity(x):return x.bit_count()%2
def evalrow(coeff,x):
    return sum(parity(x&a)<<i for i,a in enumerate(coeff))

def small():
    records={}
    for size,(p,L) in data['classical'].items():
        assert len(set(L))==len(L)==int(size)
        assert min(L)>=0 and max(L)<1<<p
        delta=min((a^b).bit_count() for a,b in combinations(L,2))
        radius=max(min((a^b).bit_count() for b in L) for a in range(1<<p))
        assert delta>=3 and radius<=2
        records[size]=dict(qubits=p,minimum_distance=delta,covering_radius=radius)
    for size,blocks in data['arrays'].items():
        p=5 if size=='3' else 6
        assert len(blocks)==int(size) and sorted(sum(blocks,[]))==list(range(1<<p))
        ranks=[]
        for L in blocks:
            rows=[[1]*len(L)]
            for a,b in combinations([0]+bits(p),2):
                f=[(-1)**parity(s&(a^b)) for s in L]
                assert sum(f)==0
                rows.append(f)
            # Test independent columns in F_101 via row echelon reduction.
            basis={}
            for r in rows:
                for j in range(len(r)):
                    x=r[j]%101
                    if not x:continue
                    if j in basis:r=[(a-x*b)%101 for a,b in zip(r,basis[j])]
                    else:
                        basis[j]=[a*pow(x,-1,101)%101 for a in r]
                        break
            assert len(basis)==len(L)
            ranks.append(len(basis))
        records[size]=dict(qubits=p,block_ranks=ranks)
    assert set(map(int,records))==set(range(2,32))
    return records

def templates(k,kind):
    # Return a list of partitions, each block written as offset and basis.
    B=1<<k
    K=bits(k)
    if kind=='menu':
        z=B//2
        types=[
          [(a,[1]) for a in range(0,16,2)],
          [(0,[2,4]),(1,[2,4])]+[(a,[1]) for a in range(8,16,2)],
          [(0,[2,4]),(1,[2,8]),(5,[2,13]),(12,[1]),(14,[1])],
          [(a,[2,4]) for a in (0,1,8,9)]]
        return [[(z*b,bits(k-1)+[z*i for i in D]) for b,D in L] for L in types]
    assert kind=='top'
    W=[2*B,4*B,7*B]
    seven=[(0,bits(k+1))]
    for i,h in enumerate([1,2,1]):
        u=[x for x in K if x!=h]+[W[i]]
        seven.extend([(W[(i+1)%3]^c,u) for c in (0,h)])
    # Any coset of the first small direction works for the 8-way partition.
    U=seven[1][1]
    return [seven,[(s,U) for s in span([1,B,4*B])]]

def seed(k,kind):
    B=1<<k
    keys=data['seeds'][str(k)][kind]
    low=11 if k==4 else 16
    assert len(keys)==B and keys[0]==0 and len(set(span(keys[:low])))==8*B
    families=templates(k,kind)
    assert list(map(len,families))==([8,6,5,4] if kind=='menu' else [7,8])
    stats={}
    for parts in families:
        allrows=[]
        for base,D in parts:
            allrows.extend(base^x for x in span(D))
            cols=[evalrow(D,x) for x in keys]
            assert len(set(cols))==B
            assert {a^b for a in cols[:low] for b in cols[:low]}==set(range(1<<len(D)))
            stats[1<<len(D)]=stats.get(1<<len(D),0)+1
        assert sorted(allrows)==list(range(8*B))
    return dict(k=k,kind=kind,first=low,full=B,blocks=stats)

def columns(k,d,kind):
    r=min(k,5)
    L=data['seeds'][str(r)][kind]
    low=11 if r==4 else 16
    # Use the short list on every fibre before adding optional columns.
    large=[c+(i<<(r+3)) for sub in [L[:low],L[low:]] for i in range(1<<(k-r)) for c in sub]
    assert low*(1<<(k-r))<=d<=len(large)
    return large[:d]

def slot_counts(M,loss):
    assert 0<=loss<=4*M
    if loss==1:return {7:1,8:M-1}
    q,r=divmod(loss,4)
    z={4:q,5:0,6:0,8:0}
    if r==1:z.update({4:q-1,5:1,6:1})
    elif r:z[8-r]=1
    z[8]=M-sum(z.values())
    return z

def run():
    tiny=small()
    checked=[seed(k,c) for k in [4,5] for c in ['menu','top']]
    chain=[]
    prev=32
    for k in range(4,10):
        B=1<<k
        start=11 if k==4 else B//2+2
        for d in range(start,B+1):
            lo,hi=1<<(d-k-2),1<<(d-k-1)
            assert prev==lo
            prev=hi
            M=1<<(d-k-4)
            for loss in (range(4*M+1) if hi<=4096 else [0,1,2,3,4,5,6,M,4*M-3,4*M-2,4*M-1,4*M]):
                if loss>4*M:continue
                c=slot_counts(M,loss)
                assert min(c.values())>=0 and sum(c.values())==M and sum(x*y for x,y in c.items())==hi-loss
        # Direct dual checks for both extremal column counts after lifting.
        for kind in ['menu','top']:
            r=min(k,5)
            newbits=bits(k+3)[r+3:]
            for d in [start,B]:
                C=columns(k,d,kind)
                for D in {tuple(y) for L in templates(r,kind) for _,y in L}:
                    basis=list(D)+newbits
                    proj=[evalrow(basis,c) for c in C]
                    assert len(set(proj))==d
                    assert len({a^b for a in proj for b in proj})==1<<len(basis)
        chain.append(dict(k=k,first_d=start,last_d=B,first_exponent=start-k-2,last_exponent=B-k-1))
    return dict(passed=True,small=tiny,seeds=checked,bands=chain)
if __name__=='__main__':
    if not __debug__:raise SystemExit('run with assertions enabled')
    obj=run()
    print(obj['seeds'],obj['bands'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
