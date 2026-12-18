"""Reconstruct the unique perfect parent for the two-insertion theorem.
Use 'python -B -I -X utf8 dimension_recover.py LENGTH words.json' on a JSON list
of distinct nonnegative integers. The least significant bit is position 0.
No arguments runs small deterministic tests. The algorithm needs an explicit
input list; for huge lengths this is intended as a reference implementation."""
import json,sys
from itertools import combinations
from pathlib import Path
from random import Random

def counts(t,r,perfect_count=1,extended=False):
    """Counts of labeled codes per perfect parent by number of insertions."""
    from math import comb
    if type(t) is not int or t<4:raise ValueError('need t>=4')
    n=1<<t
    if not 0<=r<=(8 if n==16 else n-4):raise ValueError('outside theorem')
    A=1<<(n-1-t)
    O=(n-1)*A
    m=n//2
    mul=perfect_count*(2 if extended else 1)
    s=r-m+1
    return dict(complete=mul*comb(A,r),
        one=(mul*O*comb(A-m,s) if s>=0 else 0),
        two=(mul*O*comb(m,2)//2 if r==n-4 else 0))

def recover(length,words):
    if type(length) is not int or length<15:raise ValueError('need length at least 15')
    n=length+length%2
    if n&(n-1):raise ValueError('expected a power of 2 or one less')
    V=list(words)
    if n-n.bit_length()>len(V).bit_length():raise ValueError('size below half the packing bound')
    m=n//2
    target=1<<(n-n.bit_length())
    r=target-len(V)
    if not 0<=r<=(8 if n==16 else n-4):raise ValueError('size outside theorem')
    if any(type(x) is not int or x<0 or x.bit_length()>length for x in V):raise ValueError('invalid word')
    if len(set(V))!=len(V):raise ValueError('duplicates')
    mask=(1<<n)-1
    bit=[1<<i for i in range(n)]
    pairs=[a^b for a,b in combinations(bit,2)]
    parity=0 if length<n else V[0].bit_count()%2
    if length==n and any(x.bit_count()%2!=parity for x in V):raise ValueError('mixed parity')
    def extend(x):return x|((x.bit_count()&1)<<(n-1))
    def decode(x):return x^parity if length==n else x&((1<<length)-1)
    def cover(S):
        seen=set()
        for x in S:
            for d in bit:
                z=x^d
                if z in seen:raise ValueError('distance requirement violated')
                seen.add(z)
        return seen
    C={extend(x) if length<n else x^parity for x in V}
    cover(C)
    unpaired={x for x in C if x^mask not in C}
    graph={x:{x^mask^j for j in pairs if x^mask^j in C} for x in unpaired}
    centers={x for x,N in graph.items() if len(N)>=3}
    assert len(centers)<=2
    P=C-centers
    P=P|{x^mask for x in P}
    assert 0<=target-len(P)<=n-4
    hits=cover(P)
    for z in range(1<<(n-1)):
        if len(P)==target:break
        x=extend(z)
        if all((x^d) not in hits for d in bit):
            P.update((x,x^mask))
            for d in bit:hits.update((x^d,x^d^mask))
    assert len(P)==target and len(cover(P))==1<<(n-1)
    assert centers==C-P
    conflicts={x:{x^j for j in pairs if x^j in P} for x in centers}
    assert all(len(N)==m for N in conflicts.values())
    mandatory=set().union(*conflicts.values())
    assert mandatory<=P-C
    optional=(P-C)-mandatory
    assert (P-mandatory-optional)|centers==C
    if len(centers)==2:
        a,b=centers
        assert r==n-4 and len(conflicts[a]&conflicts[b])==2 and not optional
        assert (a^b).bit_count()==4 and sum(map(len,graph.values()))==2*n
    if len(centers)==1:
        assert len(optional)==r-m+1
    conv=lambda s:sorted(map(decode,s))
    return dict(length=length,size=len(C),deficit=r,completion=not centers,
                parent=conv(P),insertions=conv(centers),conflicts=conv(mandatory),
                extra_deletions=conv(optional))

def regression():
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from completion_examples import H,nonlinear
    R=Random(8715)
    verified=0
    for P in [H(4),nonlinear()]:
        def test(C,I):
            nonlocal verified
            for flip in [None,0,1]:
                def convert(x):return x if flip is None else (x|((x.bit_count()%2)<<15))^flip
                res=recover(15+int(flip is not None),[convert(x) for x in C])
                assert res['parent']==sorted(map(convert,P))
                assert res['insertions']==sorted(map(convert,I))
                verified+=1
        for r in range(9):
            test(P-set(R.sample(sorted(P),r)),set())
            Z=R.sample(sorted(x for x in P if x<16384),(r+1)//2)
            test(P-set(Z)-{x^32767 for x in Z[:r//2]},set())
        outside=sorted(set(range(1<<15))-P)
        for v in R.sample(outside,12):
            cut={x for x in P if (x^v).bit_count()<=2}
            opposite={x^32767 for x in cut}
            for drop in [set(),{min(opposite)},{min(P-cut-opposite)}]:
                test((P-cut-drop)|{v},{v})
    assert verified==324
    return dict(passed=True,full_inputs=verified,seed=8715,parents=2,
                per_length15_parent_at_2040=counts(4,8),per_length31_parent_at_boundary=counts(5,28))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    if len(sys.argv)==1:
        out=regression()
        print(out)
        Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    elif len(sys.argv)==3:
        print(json.dumps(recover(int(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text(encoding='utf8')))))
    else:raise SystemExit('usage: dimension_recover.py [LENGTH words.json]')
