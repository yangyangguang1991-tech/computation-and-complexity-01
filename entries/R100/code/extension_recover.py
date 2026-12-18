"""Classical parent recovery for the n-2 theorem. No third-party modules.
The public function recover(length,words) accepts an explicit binary list.
An internal routine uses the exact uncovered set, unpaired words and deficit.
Run with no arguments for regression, or supply LENGTH words.json."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
import json,sys

def counts(n,r):
    if n<32 or n&(n-1) or not 0<=r<=n-2: raise ValueError('outside the theorem')
    A=(1<<(n-1))//n
    O=(n-1)*A
    m=n//2
    N2=O*comb(m,2)//2
    N1=O*m*(comb(n-2,2)-(m-1))//2
    N0=O*(O-1-comb(n,2)+m)//2-N1-N2
    def C(a,b):return comb(a,b) if 0<=b<=a else 0
    return dict(deletion=C(A,r),single=O*C(A-m,r+1-m),
        double_by_overlap=[v*C(A-n+h,r+2-n+h) for h,v in enumerate([N0,N1,N2])])

def neighbors(n,X):
    return {x^(1<<i) for x in X for i in range(n)}

def local(n,r,U,W):
    """W consists of individual uncovered odd words, not complement classes."""
    mask=(1<<n)-1
    bits=[1<<i for i in range(n)]
    assert len(W)==n*r and (len(U)+r)%2==0
    deg={x:sum((x^mask^a^b) in U for a,b in combinations(bits,2)) for x in U}
    edges=sum(deg.values())//2
    nonisolated={x for x in U if deg[x]}
    high={x for x in U if deg[x]>=3}
    if not edges:guesses=[set()]
    elif edges==1:guesses=[{x} for x in sorted(nonisolated)]
    elif len(high)==2:guesses=[high]
    else:guesses=[{max(U,key=deg.get)}]
    def touched(H):return Counter(y^k for y in H for k in bits)
    def test(I):
        H=W|neighbors(n,I)
        paired={x^mask for x in U-I}
        cover=neighbors(n,paired)
        if len(cover)!=n*len(paired) or not cover<=H:return
        H=H-cover
        rest={x for x,num in touched(H).items() if num==n}-I
        if len(rest)*n!=len(H) or neighbors(n,rest)!=H:return
        D=paired|rest
        if len(D)!=r+len(I) or D&I:return
        conflict={x:{p for p in D if (x^p).bit_count()==2} for x in I}
        if any(len(v)!=n//2 for v in conflict.values()):return
        required=set().union(*conflict.values())
        return I,D,required,edges
    ok=[z for guess in guesses if (z:=test(guess)) is not None]
    if not ok and not edges and not U and r==n-2:
        x=next(x for x,num in touched(W).items() if num==n-2)
        a,b=[i for i in bits if x^i not in W]
        z=x^a^b
        ok=[test({z,z^mask})]
    if len(ok)!=1 or not ok[0]:raise ValueError('no unique parent recovered')
    return ok[0]

def recover(length,words):
    if type(length) is not int or length<15:raise ValueError('length must be >=15')
    V=list(words)
    n=length+length%2
    if n&(n-1) or n-n.bit_length()>len(V).bit_length():raise ValueError('length or size')
    A=(1<<(n-1))//n
    r=A-len(V)
    if not 0<=r<=n-2:raise ValueError('size outside theorem')
    if any(type(x) is not int or x<0 or x.bit_length()>length for x in V):raise ValueError('invalid word')
    mask=(1<<n)-1
    parity=0 if length<n else V[0].bit_count()&1
    def extend(x):return x|((x.bit_count()&1)<<(n-1))
    def undo(x):return x^parity if length==n else x&((1<<length)-1)
    C={extend(x) if length<n else x^parity for x in V}
    if len(C)!=len(V) or any(x.bit_count()%2 for x in C):raise ValueError('duplicate or mixed parity')
    U={x for x in C if x^mask not in C}
    if n==16 and U:raise ValueError('n=16 routine only for antipodal inputs')
    taken=neighbors(n,C)
    if len(taken)!=n*len(V):raise ValueError('distance violated')
    W={extend(x)^1 for x in range(1<<(n-1))}-taken
    I,D,T,b=local(n,r,U,W)
    P=(C-I)|D
    assert len(P)==A and len(neighbors(n,P))==1<<(n-1)
    assert P-C==D and C-P==I
    conv=lambda Z:sorted(map(undo,Z))
    return dict(length=length,deficit=r,edges=b,parent=conv(P),insertions=conv(I),
        conflicts=conv(T),extra_deletions=conv(D-T),completion=not I,maximal=D==T)

def explicit():
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from completion_examples import H,nonlinear
    R=Random(8800)
    cases=0
    for P in [H(4),nonlinear()]:
        def check(C,I):
            nonlocal cases
            for f in (None,0,1):
                def cv(x):return x if f is None else (x|((x.bit_count()&1)<<15))^f
                st=recover(15+int(f is not None),[cv(x)for x in C])
                assert st['parent']==sorted(map(cv,P)) and st['insertions']==sorted(map(cv,I))
                cases+=1
        for j in range(8):
            D=set(R.sample(sorted(x for x in P if x<16384),j))
            check(P-D-{x^32767 for x in D},set())
        for u in R.sample(sorted(set(range(1<<15))-P),16):
            D={x for x in P if (x^u).bit_count()<=2}
            I={u,u^32767}
            check((P-D-{x^32767 for x in D})|I,I)
    return cases

def sparse():
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from extension_quantum import model
    n=32
    mask=(1<<n)-1
    R=Random(8831)
    stats=Counter()
    edges=Counter()
    for kept in (0,2,6):
        member,u,v=model(n,kept)
        masks=[(1<<i)|(1<<j)for i,j in combinations(range(n),2)]
        def cuts(u):return {u^z for z in masks if member(u^z)}
        def extra(F,k):
            out=set()
            while len(out)<k:
                p=R.randrange(1<<32)
                if member(p) and p not in F:out.add(p)
            return out
        def check(I,D,tag):
            assert all(map(member,D)) and not any(map(member,I))
            assert len(neighbors(n,I))==n*len(I)
            assert neighbors(n,I)<=neighbors(n,D)
            W=neighbors(n,D)-neighbors(n,I)
            U={x^mask for x in D if x^mask not in D}|{x for x in I if x^mask not in I}
            ins,dele,req,b=local(n,len(D)-len(I),U,W)
            assert ins==I and dele==D and req==set().union(*(cuts(x) for x in I))
            stats[tag]+=1
            edges[b]+=1
        for r in range(n-1):
            check(set(),extra(set(),r),'subset')
        A=cuts(u)
        opp=sorted(x^mask for x in A)
        for opt in range(16):
            for j in range(opt+1):
                check({u},A|set(opp[:j])|extra(A|set(opp),opt-j),'single')
        for t in (v,20<<16,u^mask,u^mask^5, v^mask,u^255):
            assert not member(t) and (t^u).bit_count()>=4
            B=cuts(t)
            T=A|B
            h=len(A&B)
            tag='double_'+str(h)
            for opt in range(h+1):
                check({u,t},T|extra(T,opt),tag)
                check({u,t},T|set(sorted({x^mask for x in T}-T)[:opt]),tag)
    assert edges[1]>0 and all(stats['double_'+str(h)] for h in range(3))
    return dict(cases=sum(stats.values()),by_type=dict(stats),one_edge=edges[1])
def run():
    return dict(passed=True,full_inputs=explicit(),sparse_inputs=sparse(),counts_at_31=counts(32,30))
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if len(sys.argv)==1:
        obj=run()
        print(obj['full_inputs'],obj['sparse_inputs'])
        Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
    elif len(sys.argv)==3:
        print(json.dumps(recover(int(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text(encoding='utf8')))))
    else:raise SystemExit('usage: extension_recover.py [LENGTH words.json]')
