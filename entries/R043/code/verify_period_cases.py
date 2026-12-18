"""Independent counts for the obstructions, edge classifications and inverse time queries."""
from collections import Counter
from itertools import permutations, product
from random import Random
import json

from cyclic_clocks import clocks
from period_optimal import construction
from period_divisors import Certificate


def three_history_candidates():
    found=[]
    before_parity=[]
    # Index roles by ternary exponent ascending. The period bounds are literal divisibility tests.
    for binary in permutations((1,2,3,4)):
        base=[2**a*3**b for b,a in enumerate(binary,1)]
        if max(base)>216 or binary[3]!=1 or base[0]>24:
            continue
        vals=[[t for t in range(1,217) if 1296%t==0 and t%u==0] for u in base]
        vals[0]=[t for t in vals[0] if t<=24]
        for periods in product(*vals):
            before_parity.append([list(binary),list(periods)])
            if binary[0]==3 or (binary[0]==2 and periods[0]==24):
                continue
            found.append([list(binary),list(periods)])
    assert found==[[[2,4,3,1],[12,144,216,162]]]
    return {"before_two_obstructions":before_parity,"after":found}


def parity_obstruction():
    passing=0
    for key in range(1<<12):
        first=[(key>>j)&1 for j in range(12)]
        word=first+[1-x for x in first]
        if all(len({(word[t],word[(t+1)%24],word[(t+2)%24]) for t in range(h,24,3)})==8
               for h in range(3)):
            passing+=1
    assert passing==0
    return {"complemented_binary_words":4096,"triple_history_solutions":passing}


def histogram_checks():
    tested=0
    # A letter restricted to one trit is a subset of eight binary residues.
    for size in range(256):
        mask=[(size>>j)&1 for j in range(8)]
        if all(mask[j]==mask[j+4] for j in range(4)):
            tested+=1
            for s in range(3):
                hits=[(t%3==s and bool(mask[t%8])) for t in range(24)]
                assert hits==hits[12:]+hits[:12]
    return {"binary_residue_masks":256,"invariant_masks":tested,"trit_classes":3}


def check_words(p,l,r,words,offsets,queries):
    q=p*l
    cert=Certificate([q]*r,words)
    assert not cert.reason
    periods=[p**i*l**(r+1-i) for i in range(1,r+1)]
    assert periods==cert.sizes and sum(periods)==p*l*(l**r-p**r)//(l-p)
    windows=[]
    for w in words:
        assert len(set(Counter(w).values()))==1 and len(set(w))==q
        length=next(k for k in range(1,r+1)
                    if len({tuple(w[(t+j)%len(w)] for j in range(k)) for t in range(len(w))})==len(w))
        windows.append(length)
    assert max(windows)==r
    for t in queries:
        ys=[w[(t+h)%len(w)] for w,h in zip(words,offsets)]
        actual,trace=cert.decode(offsets,ys)
        assert actual==t%cert.deadline and len(trace)==2*r
    return {"p":p,"l":l,"r":r,"periods":periods,"history":windows,"queries":len(queries)}


def main():
    rng=Random(20261211)
    cases=[]
    for p,l,limit in ((2,3,7),(2,5,5),(3,5,4),(3,7,3),(5,7,3),(7,11,2)):
        for r in range(1,limit+1):
            n=(p*l)**r
            queries=list(range(n)) if (p,l)==(2,3) and r<=4 else [rng.randrange(-2*n,3*n) for _ in range(41)]
            offsets=[rng.randrange(-2*n,3*n) for _ in range(r)]
            words,_=construction(p,l,r)
            cases.append(check_words(p,l,r,words,offsets,queries))
    old=list(clocks().values())
    cert=Certificate([6]*4,old)
    offsets=[-7,188,21,6]
    for t in range(1296):
        settings=[w[(t+h)%len(w)] for w,h in zip(old,offsets)]
        assert cert.decode(offsets,settings)[0]==t
    assert Certificate([],[]).decode([],[])==(0,[])
    assert Certificate([1],[[0,0]]).decode([100],[0])==(0,[])
    return {"layers":three_history_candidates(),"half_period":parity_obstruction(),"mask":histogram_checks(),
            "constructions":cases,"decoded_times":sum(c["queries"] for c in cases)+1296,
            "old_clock_full_inverse":1296,"trivial_deadline_checks":2}


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
