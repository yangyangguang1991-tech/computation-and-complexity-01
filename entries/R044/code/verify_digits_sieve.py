"""Independent arithmetic check via triplets of coprime composites, without factoring the input."""
from math import gcd, isqrt
from pathlib import Path
from itertools import combinations
from collections import Counter
from hashlib import sha256
import json
import digits_periods as candidate


def sieve(N):
    # Enumerate all a<b<c, abc<=N, each composite and pairwise coprime.
    # Mark multiples by the existence of those divisors, independently of exponent weights.
    composite = bytearray(N+1)
    for k in range(2,isqrt(N)+1):
        for j in range(k*k,N+1,k):
            composite[j]=1
    bad=bytearray(N+1)
    triples=0
    for a in range(4,N):
        if a*a*a>N:
            break
        if not composite[a]:
            continue
        for b in range(a+1,isqrt(N//a)+1):
            if not composite[b] or gcd(a,b)!=1:
                continue
            for c in range(b+1,N//(a*b)+1):
                if not composite[c] or gcd(c,a*b)!=1:
                    continue
                triples+=1
                for k in range(a*b*c,N+1,a*b*c):
                    bad[k]=1
    # Each marked residual contributes one stop to all multiples.
    predicted = [[n] for n in range(N+1)]
    for r in range(1,N+1):
        if bad[r]:
            for n in range(r,N+1,r):
                predicted[n].append(n//r)
    digest = sha256()
    for n in range(1,N+1):
        target=sorted(predicted[n])
        result=candidate.analyze(n)
        assert result["all_calendars_decode"]==bool(not bad[n]),n
        assert result["terminal_moduli"]==target,n
        digest.update((str(n)+" "+",".join(map(str,target))+"\n").encode("ascii"))
    rows=json.loads(Path(__file__).with_name("digits_periods.json").read_text(encoding="ascii"))
    assert rows["bound"]==N and sum(rows["bad_by_prime_count"].values())==sum(bad)
    return dict(bound=N,triples=triples,bad_periods=sum(bad),first=bad.index(1),
                stops=sum(map(len,predicted[1:])),sequence_sha256=digest.hexdigest(),
                first_twenty=[i for i,x in enumerate(bad) if x][:20])


if __name__=="__main__":
    print(json.dumps(sieve(100000),indent=2))
