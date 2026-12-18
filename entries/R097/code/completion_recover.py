"""Recover the parent of a binary (15,M,3) or (16,M,4) code for M>=2041.
Input words are integers (least significant bit is coordinate 0). The returned
parent is a sorted list at the input length. For an exception, 'insertion' is
the outside word and 'deleted' contains its eight conflicts in the parent.
Run with 'python -B -I -X utf8 completion_recover.py 15 input.json' (JSON integer list).
With no arguments run deterministic regression tests using completion_examples.py."""
from itertools import combinations
from pathlib import Path
from random import Random
import sys,json
FULL=(1<<16)-1
bit=tuple(1<<i for i in range(16))
pairs=tuple(a^b for a,b in combinations(bit,2))
def extend(x):
    return x|((x.bit_count()&1)<<15)
def stamp(C):
    hit=bytearray(65536)
    for x in C:
        for d in bit:
            if hit[x^d]:raise ValueError('a pair is below the minimum distance')
            hit[x^d]=1
    return hit
def recover(length,words):
    if length not in (15,16):raise ValueError('length must be 15 or 16')
    V=list(words)
    if any(type(x) is not int or not (0<=x<1<<length) for x in V):raise ValueError('invalid word')
    if not 2041<=len(V)<=2048 or len(set(V))!=len(V):raise ValueError('invalid size or duplicates')
    parity=V[0].bit_count()%2 if length==16 else 0
    if length==16 and any(x.bit_count()%2!=parity for x in V):
        raise ValueError('mixed parity is impossible at this size and distance')
    def decode(x):return x&32767 if length==15 else x^parity
    C={extend(x) if length==15 else x^parity for x in V}
    stamp(C)
    U={x for x in C if (x^FULL) not in C}
    neighbors={x:[x^FULL^p for p in pairs if x^FULL^p in C] for x in U}
    center=max(U,key=lambda x:len(neighbors[x]),default=None)
    if center is not None and neighbors[center]:
        leaves=set(neighbors[center])
        assert len(C)==2041 and len(leaves)==8 and U==leaves|{center}
        assert all(neighbors[x]==[center] for x in leaves)
        P=(C-{center})|{x^FULL for x in leaves}
        ins=decode(center)
    else:
        P=C|{x^FULL for x in U}
        seen=stamp(P)
        for t in range(1<<15):
            if len(P)==2048:break
            x=extend(t)
            if all(seen[x^d]==0 for d in bit):
                # Antipodality permits adding the complementary word as well.
                P.update([x,x^FULL])
                for d in bit:seen[x^d]=seen[x^d^FULL]=1
        ins=None
    assert len(P)==2048 and sum(stamp(P))==32768
    parent={decode(x) for x in P}
    rem=parent-set(V)
    if ins is None:assert set(V)<=parent
    else:
        assert ins not in parent and len(rem)==8
        assert rem=={x for x in parent if (x^ins).bit_count()<(3 if length==15 else 4)}
        assert (parent-rem)|{ins}==set(V)
    return dict(length=length,size=len(C),completion=ins is None,insertion=ins,
                deleted=sorted(rem),parent=sorted(parent))
def regression():
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from completion_examples import H,nonlinear
    rng=Random(204185)
    checks=0
    for P in (H(4),nonlinear()):
        def check(C,v):
            nonlocal checks
            for n,shift in [(15,None),(16,0),(16,1)]:
                def conv(x):return x if shift is None else extend(x)^shift
                z=recover(n,[conv(x) for x in C])
                assert z['parent']==sorted(conv(x) for x in P)
                assert z['insertion']==(conv(v) if v is not None else None)
                checks+=1
        for r in range(8):
            R=set(rng.sample(sorted(P),r))
            check(P-R,None)
            A=rng.sample(sorted(x for x in P if x<16384),(r+1)//2)
            R=set(A)|{x^32767 for x in A[:r//2]}
            check(P-R,None)
        for v in rng.sample(sorted(set(range(32768))-P),4):
            C={v}|{x for x in P if (x^v).bit_count()>=3}
            check(C,v)
    assert checks==120
    return dict(passed=True,cases=checks,seed=204185,parents=2,
                completion_cases=96,exception_cases=24)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    if len(sys.argv)==1:
        out=regression()
        print(out)
        Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    elif len(sys.argv)==3:
        print(json.dumps(recover(int(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text(encoding='utf8')))))
    else:raise SystemExit('usage: completion_recover.py [15|16 words.json]')
