"""Independent primal verifier. No import from the constructor or the dual test.
Enumerate the arrays and test the actual moment columns modulo 103.
"""
from pathlib import Path
from collections import Counter
import json
from functools import lru_cache

@lru_cache(None)
def test(rows,q):
    length=len(rows)
    assert len(set(rows))==length and max(rows)<(1<<q)
    signs=[[1]+[1-2*((s>>j)&1) for j in range(q)] for s in rows]
    # The Gram of outer products is the entrywise square of the row Gram.
    for i in range(q+1):
        for j in range(i):
            assert sum(v[i]*v[j] for v in signs)==0
    M=[[sum(a*b for a,b in zip(v,w))**2 for w in signs] for v in signs]
    # Independent determinant test. Change primes if the Gram determinant
    # happens to have a prime divisor. One nonzero reduction suffices.
    for p in (103,107,109,127,257,65537):
        T=[r[:] for r in M]
        for j in range(length):
            i=next((x for x in range(j,length) if T[x][j]%p),None)
            if i is None:break
            T[i],T[j]=T[j],T[i]
            r=T[j]
            inv=pow(r[j],-1,p)
            for k in range(j+1,length):
                v=T[k]
                ratio=v[j]*inv%p
                if ratio:
                    for t in range(j+1,length):v[t]=(v[t]-r[t]*ratio)%p
        else:return p
    raise ValueError('no nonzero determinant found')
def check_small(data):
    sizes={1}
    stats={}
    for key,(p,code) in data['classical'].items():
        assert all(0<=v<1<<p for v in code)
        errors=[0]+[2**i for i in range(p)]
        images=[v^e for e in errors for v in code]
        assert len(images)==(p+1)*int(key)==len(set(images))
        mixed={s^e for s in images for e in errors}
        assert mixed==set(range(2**p))
        sizes.add(int(key))
    for key,parts in data['arrays'].items():
        q=5 if key=='3' else 6
        assert len(parts)==int(key) and sorted(v for B in parts for v in B)==list(range(2**q))
        stats[key]=[test(tuple(sorted(B)),q) for B in parts]
        sizes.add(int(key))
    assert sizes==set(range(1,32))
    return stats

def catalogue(k,kind):
    # Encode the points themselves, rather than projecting the dual labels.
    n=1<<k
    if kind=='menu':
        Y=list(range(16))
        pairs=[Y[j:j+2] for j in range(0,16,2)]
        Q=[[0,2,4,6],[1,3,5,7],[8,10,12,14],[9,11,13,15]]
        five=[[0,2,4,6],[1,3,9,11],[5,7,8,10],[12,13],[14,15]]
        return [[[x+(a*n//2) for a in p for x in range(n//2)] for p in L]
            for L in [pairs,Q[:2]+pairs[4:],five,Q]]
    masks=[2*n,4*n,7*n]
    seven=[list(range(2*n))]
    for j,(s,z) in enumerate(zip(masks,[1,2,1])):
        for value in [False,True]:
            seven.append([masks[(j+1)%3]^x^offset for offset in [0,s]
                 for x in range(n) if bool(x&z)==value])
    eight=[[x^(a*n)^b^v for x in range(0,n,2) for v in (0,2*n)]
           for b in [0,1] for a in (0,1,4,5)]
    return [seven,eight]
def run():
    data=json.loads(Path(__file__).with_name('bitflip_inputs.json').read_text(encoding='utf8'))
    assert set(data['seeds'])=={'4','5'}
    checks=check_small(data)
    summary=[]
    sizes=set(range(1,32))
    for n0,fams in data['seeds'].items():
        k=int(n0)
        n=2**k
        low=11 if n==16 else 16
        for tag in ['menu','top']:
            C=fams[tag]
            assert C[0]==0 and len(C)==n and max(C)<8*n
            allparts=catalogue(k,tag)
            counts=Counter()
            primes=Counter()
            for d in range(low,n+1):
                words=[sum((bin(c&v).count('1')%2)<<(i-1) for i,c in enumerate(C[1:d],1))
                    for v in range(8*n)]
                assert len(set(words))==8*n
                # A block translated by xor has the same column moments up to
                # signs, and exactly the same squared Gram after reordering.
                for L in allparts:
                    assert sorted(words[v] for z in L for v in z)==sorted(words)
                    for P in L:
                        vals=tuple(sorted(words[v]^words[P[0]] for v in P))
                        primes[test(vals,d-1)]+=1
                        counts[len(vals)]+=1
            summary.append(dict(base=n,kind=tag,total=sum(counts.values()),sizes=dict(counts),primes=dict(primes)))
        # Count by repeated set addition independently of the quotient formula.
        if n==16:
            for d in range(low,n+1):
                M=(1<<(d-1))//(8*n)
                options=set()
                for tag in ['menu','top']:
                    coins={len(x) for x in catalogue(k,tag)}
                    reached={0}
                    for _ in range(M):reached={a+b for a in reached for b in coins}
                    options.update(reached)
                assert options==set(range(4*M,8*M+1))
                sizes.update(options)
    assert sizes==set(range(1,2049))
    return dict(passed=True,small_array_primes=checks,finite_tests=summary,dimensions_15=len(sizes),
                distinct_primal_tests=test.cache_info().misses)
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    obj=run()
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
