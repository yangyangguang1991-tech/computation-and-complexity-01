"""Local tests at length 32 without expanding a 2^26-word parent.
A syndrome fixes a coset of the extended Hamming code. Translation by a
parent word preserves conflicts and their labels, so one outsider per
nonzero syndrome suffices. This program tests the local geometry only."""
from itertools import combinations
from math import comb
from pathlib import Path
import json
def check(n=32):
    assert n==32
    bit=[1<<i for i in range(n)]
    full=(1<<n)-1
    pairs=[a^b for a,b in combinations(bit,2)]
    def syndrome(x):
        v=0
        while x:
            z=x&(-x)
            v^=z.bit_length()-1
            x^=z
        return v
    def inP(x):
        return x.bit_count()%2==0 and syndrome(x)==0
    correct={s:[p for p in pairs if syndrome(p)==s] for s in range(1,n)}
    def cuts(x):return {x^p for p in correct[syndrome(x)]}
    m=n//2
    assert all(len(C)==m for C in correct.values())
    double=single=0
    sample=None
    for s in range(1,n):
        u=1|(1<<s)
        A=cuts(u)
        assert len(A)==m and all(inP(v) for v in A)
        assert A=={u^p for p in pairs if inP(u^p)}
        leaves={x^full for x in A}
        assert not A&leaves
        # For each residual distance-(n-2) count, drop that many leaves
        # from the list of available ones and verify the recovery rule.
        for missing in range(m-2):
            U=sorted(leaves)[missing:]
            assert len(U)>=3 and all((u^x).bit_count()==n-2 for x in U)
            assert {x^full for x in U}<=A
            single+=1
        seen=set()
        for D,E in combinations(sorted(A),2):
            v=u^D^E
            assert v not in seen and (u^v).bit_count()==4 and not inP(v)
            seen.add(v)
            assert syndrome(v)==s
            B=cuts(v)
            assert B=={v^p for p in pairs if inP(v^p)}
            assert A&B=={D,E}
            cut=A|B
            assert len(cut)==n-2 and all(inP(x) for x in cut)
            verts={x^full for x in cut}
            assert not verts&cut
            high={x for x in verts if (x^u).bit_count()==n-2}
            low={x for x in verts if (x^v).bit_count()==n-2}
            assert high|low==verts and len(high)==len(low)==m and len(high&low)==2
            assert all((x^y).bit_count() not in (2,n-2) for x,y in combinations(verts,2))
            if sample is None:sample=dict(insertions=[u,v],conflicts=sorted(cut),shared=sorted(A&B))
            double+=1
        assert len(seen)==comb(m,2)
    assert double==3720 and single==434
    return dict(passed=True,n=n,syndrome_classes=n-1,single_patterns=single,
                oriented_double_patterns=double,double_per_parent=double*(1<<(n-6))//2,
                one_example=sample)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    o=check()
    print(o)
    Path(__file__).with_suffix('.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
