"""Minimum total phase states with optimal observable memory for q=p*l, p and l distinct primes."""
from argparse import ArgumentParser
import json

from word_clocks import prime_check, prime_level
from memory_clocks import clock, minimum_memory


# Every parity class contains all trit triples, and every residue modulo 18 has three distinct outputs.
TERNARY_WITH_PARITY = "000010110111210222111201202002002110222122021220121001"


def least_history(word):
    n=len(word)
    for k in range(1,n+1):
        histories={tuple(word[(i+j)%n] for j in range(k)) for i in range(n)}
        if len(histories)==n:
            return k
    raise ValueError("word is not primitive")


def tag_function(p,l,r):
    high,_=prime_level(p,r)
    m=p**(r-1)
    delta=[(high[t+1]-high[t])%p for t in range(m)]
    starts={s for s in range(m) if all(delta[(s+j)%m]==1 for j in range(r-1))}
    if len(starts)!=2:
        raise ValueError("two adjacent exceptional histories were expected")
    first=next(j for j in sorted(starts) if (j+1)%m in starts)
    tag=[0]*p
    tag[(first+(1 if p==2 else 2))%p]=1
    jumps=[(tag[(j+1)%p]-tag[j%p])%l for j in (first,first+1)]
    assert jumps[0]!=jumps[1]
    return high,tag


def construction(p,l,r):
    if (any(type(a) is not int or not prime_check(a) for a in (p,l)) or
            p==l or type(r) is not int or r<1):
        raise ValueError("two distinct primes and a positive integer locality are required")
    p,l=sorted((p,l))
    q=p*l
    if r==1:
        return [list(range(q))],"single"
    small_bad=minimum_memory(p,r)>r
    big_bad=minimum_memory(l,r)>r
    tagged=p if small_bad else l if big_bad else None
    special=small_bad and big_bad
    if special and (p,l,r)!=(2,3,3):
        raise ValueError("unhandled exceptional prime pair")
    high,tag=(None,None)
    if tagged is not None:
        other=l if tagged==p else p
        high,tag=tag_function(tagged,other,r)
    words=[]
    for i in range(1,r+1):
        j=r+1-i
        # Each time index is read in the two coprime prime-power calendars.
        if tagged==p and i==r:
            w=[high[t%len(high)]+p*((t+tag[t%p])%l) for t in range(p**i*l)]
        elif tagged==l and j==r:
            w=[(t+tag[t%l])%p+p*high[t%len(high)] for t in range(p*l**j)]
        elif special and j==r:
            w=[t%2+2*int(a) for t,a in enumerate(TERNARY_WITH_PARITY)]
        else:
            a=clock(p,i) if i==r else prime_level(p,i)[0]
            b=clock(l,j) if j==r else prime_level(l,j)[0]
            w=[a[t%len(a)]+p*b[t%len(b)] for t in range(p**i*l**j)]
        words.append(w)
    method="wrapped trits and tagged binary" if special else ("separate clocks" if tagged is None else f"tagged prime {tagged}")
    return words,method


def report(p,l,r):
    words,method=construction(p,l,r)
    p,l=sorted((p,l))
    return {"primes":[p,l],"locality":r,"method":method,"periods":list(map(len,words)),
            "histories":[least_history(w) for w in words],"words":words}


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("params",nargs="*",type=int,metavar="INTEGER")
    args=parser.parse_args()
    if len(args.params) not in (0,3):
        parser.error("supply p, l and r together")
    if args.params:
        out=report(*args.params)
    else:
        pairs=[(2,3,2),(2,3,3),(2,3,4),(2,5,3),(3,5,2),(3,5,3),(5,7,2)]
        out={f"{p}x{l}^{r}":report(p,l,r) for p,l,r in pairs}
    print(json.dumps(out,sort_keys=True))
