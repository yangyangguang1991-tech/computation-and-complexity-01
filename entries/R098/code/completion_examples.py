"""Construct two length-15 perfect codes and test all outside replacements.
This tests explicit instances. The universal proof does not require a database."""
from math import comb
from itertools import combinations
from pathlib import Path
from collections import Counter
import json
def H(t):
    n=2**t-1
    def syndrome(x):
        a=0
        while x:
            b=x&(-x)
            a^=b.bit_length()
            x-=b
        return a
    return {x for x in range(1<<n) if not syndrome(x)}
def nonlinear():
    Y=H(3)
    u=min(Y-{0})
    out={x|((x^y)<<7)|(((x.bit_count()+(y==u))&1)<<14) for x in range(128) for y in Y}
    assert 0 in out and any((x^y) not in out for x in out for y in out)
    return out
ALL=(1<<15)-1
one=[1<<i for i in range(15)]
two=[a^b for a,b in combinations(one,2)]
def test(P):
    assert len(P)==2048 and all((x^ALL) in P for x in P)
    owner={}
    for x in P:
        for e in [0]+one:
            assert x^e not in owner
            owner[x^e]=x
    assert len(owner)==1<<15
    sample=None
    stats=Counter()
    for v in range(1<<15):
        if v in P:continue
        deleted={owner[v^e] for e in [0]+one}
        assert len(deleted)==8 and owner[v] in deleted
        assert sorted((v^p).bit_count() for p in deleted)==[1]+[2]*7
        opposite={p^ALL for p in deleted}
        assert not opposite&deleted and opposite<=P
        assert sorted((v^p).bit_count() for p in opposite)==[13]*7+[14]
        level3={owner[v^e] for e in two}-deleted
        assert len(level3)==28
        stats[tuple([len(deleted),len(opposite),len(level3)])]+=1
        if sample is None:
            A=(P-deleted)|{v}
            extend=lambda z:z|((z.bit_count()&1)<<15)
            vs=[extend(z) for z in A]
            hist=Counter((a^b).bit_count() for a,b in combinations(vs,2))
            assert min(hist)==4 and hist[14]==8
            assert (A-{v})|{w^ALL for w in opposite}==P
            sample=dict(v=v,deleted=sorted(deleted),opposite=sorted(opposite),
                        extended_histogram=dict(sorted(hist.items())))
    assert stats=={(8,8,28):30720}
    return dict(outside=sum(stats.values()),sample=sample)
def totals():
    # Orbit-stabilizer sums from the three printed column groups in Table II
    # of Ostergard & Pottonen, arXiv:0806.2513 p.5. The primary source is
    # the authority for the perfect-code count, not the two examples above.
    cols=[1268915796423475200,128789436096921600,41280996556800]
    n=sum(cols)
    assert n==1397746513516953600
    exc=n*30720
    assert exc==42938772895240814592000
    return [dict(M=m,completable=n*comb(2048,m),exceptional=exc if m==2041 else 0,
                 length15=n*comb(2048,m)+(exc if m==2041 else 0),
                 length16=2*(n*comb(2048,m)+(exc if m==2041 else 0)))
            for m in range(2041,2049)]
def run():
    return dict(passed=True,labelled_counts=totals(),linear=test(H(4)),nonlinear=test(nonlinear()))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    out=run()
    print(out['linear'],out['nonlinear'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
