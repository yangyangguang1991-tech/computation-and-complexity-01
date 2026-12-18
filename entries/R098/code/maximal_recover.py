"""Recover a perfect parent at binary lengths 2^t-1 or 2^t, t>=3.
The caller supplies the explicit word list. No prior database or numerical
package is used. With no arguments runs small deterministic regression tests.
With two arguments the input is a length and a JSON array of integers."""
from itertools import combinations
from pathlib import Path
from random import Random
import sys,json
def recover(length,words):
    if type(length) is not int or length<7:raise ValueError('length must be >=7')
    n=length+(length%2)
    if n&(n-1):raise ValueError('length must be 2^t-1 or 2^t')
    V=list(words)
    if not V or n-n.bit_length()>len(V).bit_length():raise ValueError('size below half the packing bound')
    m=n//2
    A=(1<<(n-1))//n
    if not A-m+1<=len(V)<=A:raise ValueError('size outside the completion theorem')
    if any(type(x) is not int or x<0 or x.bit_length()>length for x in V):raise ValueError('invalid word')
    if len(V)!=len(set(V)):raise ValueError('repeated word')
    full=(1<<n)-1
    flip=tuple(1<<i for i in range(n))
    pairs=tuple(i^j for i,j in combinations(flip,2))
    def extend(x):return x|((x.bit_count()&1)<<(n-1))
    parity=V[0].bit_count()%2 if length==n else 0
    if length==n and any(x.bit_count()%2!=parity for x in V):
        raise ValueError('mixed parity is impossible at this size and distance')
    def decode(x):return x^parity if length==n else x&((1<<length)-1)
    def covered(P):
        seen=set()
        for x in P:
            for f in flip:
                v=x^f
                if v in seen:raise ValueError('minimum distance violated')
                seen.add(v)
        return seen
    C={extend(x) if length<n else x^parity for x in V}
    covered(C)
    U={x for x in C if (x^full) not in C}
    neighbors={x:{x^full^p for p in pairs if x^full^p in C} for x in U}
    star=max(U,key=lambda x:len(neighbors[x]),default=None)
    if star is not None and neighbors[star]:
        leaves=neighbors[star]
        assert len(C)==A-m+1 and len(leaves)==m and U==leaves|{star}
        assert all(neighbors[x]=={star} for x in leaves)
        P=(C-{star})|{x^full for x in leaves}
        insertion=decode(star)
    else:
        P=C|{x^full for x in U}
        seen=covered(P)
        # Covered words only accumulate. A rejected center can never become
        # a valid addition later, so one sweep suffices.
        for z in range(1<<(n-1)):
            if len(P)==A:break
            x=extend(z)
            if all((x^f) not in seen for f in flip):
                P.update((x,x^full))
                for f in flip:seen.update((x^f,x^f^full))
        insertion=None
    assert len(P)==A and len(covered(P))==1<<(n-1)
    parent={decode(x) for x in P}
    deleted=parent-set(V)
    if insertion is None:assert set(V)<=parent
    else:
        assert len(deleted)==m and insertion not in parent
        assert deleted=={x for x in parent if (x^insertion).bit_count()<(3 if length<n else 4)}
        assert (parent-deleted)|{insertion}==set(V)
    return dict(length=length,size=len(C),completion=insertion is None,insertion=insertion,
                deleted=sorted(deleted),parent=sorted(parent))
def regression():
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from completion_examples import H,nonlinear
    rng=Random(8615)
    data=[]
    for P,k,kind in [(H(3),7,'Hamming'),(H(4),15,'Hamming'),(nonlinear(),15,'Vasilev')]:
        good=bad=0
        def test(C,ins):
            nonlocal good,bad
            for shift in (None,0,1):
                def conv(x):return x if shift is None else (x|((x.bit_count()&1)<<k))^shift
                R=recover(k+int(shift is not None),[conv(i) for i in C])
                assert R['parent']==sorted(conv(i) for i in P)
                assert R['insertion']==(None if ins is None else conv(ins))
                if ins is None:good+=1
                else:bad+=1
        for j in range((k+1)//2):
            if k==7:
                for D in combinations(sorted(P),j):test(P-set(D),None)
            else:
                test(P-set(rng.sample(sorted(P),j)),None)
                W=rng.sample(sorted(i for i in P if i<16384),(j+1)//2)
                test(P-(set(W)|{i^32767 for i in W[:j//2]}),None)
        outside=sorted(set(range(1<<k))-P)
        for x in (outside if k==7 else rng.sample(outside,4)):
            test({x}|{i for i in P if (x^i).bit_count()>=3},x)
        data.append(dict(length=k,kind=kind,completion=good,exception=bad))
    total=sum(row['completion']+row['exception'] for row in data)
    assert total==2547
    return dict(passed=True,cases=total,seed=8615,by_parent=data)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    if len(sys.argv)==1:
        out=regression()
        print(out)
        Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    elif len(sys.argv)==3:
        print(json.dumps(recover(int(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text(encoding='utf8')))))
    else:raise SystemExit('usage: maximal_recover.py [length words.json]')
