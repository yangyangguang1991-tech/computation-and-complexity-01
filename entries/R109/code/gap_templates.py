"""Exact constructions for two-site hits under six-site detection.
A component is (kind, list of target vectors); P is a path, C a cycle,
S a single-site hit and I an unused physical site.
"""
from pathlib import Path
from collections import Counter
from itertools import permutations
from math import ceil
import json

def phi(x,d):
    # No fixed vector except zero. The last block uses t^3+t+1 if d is odd.
    assert d>=2
    y=0
    i=0
    while d-i>0:
        k=3 if d-i==3 else 2
        a=(x>>i)&((1<<k)-1)
        b=((2*a)&((1<<k)-1))^((a>>(k-1))*3)
        y|=b<<i
        i+=k
    return y

def lines(d,base):
    # Partition all nonzero vectors outside a fixed base-subspace.
    assert d>=base>=2 and (d-base)%2==0
    for w in range(base,d,2):
        for a in range(1<<w):
            x=(1<<w)+a;y=(2<<w)+phi(a,w)
            yield [x,y,x^y]

def spread(d):
    base=2 if d%2==0 else 3
    return [[1,2,3]]+list(lines(d,base)), ([] if base==2 else [4,5,6,7])

def lay(triple,r,p,word):
    o=[triple[p.index(j)] for j in range(3)]
    return [((o[i%3]<<r)+t) for i,t in enumerate(word)]
P5=[( (0,1,2), (3,6,5,2,5,7,1,2,3,0,1,1) ),
    ( (0,1,2), (4,0,4,5,3,6,6,4,2,7,7,0) )]
F5=[( (2,0,1), (0,0,0,1,2,3,5,4,1,4,6,2) ),
    ( (2,1,0), (0,4,4,1,6,7,5,0,5,4,2,6) ),
    ( (0,1,2), (2,1,3,3,3,0,7,5,2,6,7,1) ),
    ( (1,0,2), (2,5,7,3,7,4,7,1,6,6,3,5) )]
C4=(3,3,4,5,0,5,1,6,6,0,2,0)
P4=[(5,7,2,1,2,1,7,6,0,4,4,4),
    (6,4,0,0,1,1,4,7,2,5,5,4),
    (0,2,2,4,7,1,2,3,0,1,1,4)]

def template(m,d):
    ell=m-1
    N=1<<ell
    out=[]
    def path(w):out.append(('P',[N+v for v in w]))
    def cyc(w):out.append(('C',[N+v for v in w]))
    if d==0:
        for i in range(N//2):path([i,N//2+phi(i,ell-1)])
    if d==1:
        groups,left=spread(ell)
        if left:
            z=left[0]^left[1]
            j=next(i for i,t in enumerate(groups) if z in t)
            groups[j].remove(z);groups[j].insert(1,z)
            groups[j],groups[-1]=groups[-1],groups[j]
            path(left[:2]);path([left[2]]);path([left[3]])
        cyc(groups[0])
        for g in groups[1:]:path(g)
    if d==2:
        # Each directed B-edge gives a four-edge path except one cut edge per cycle.
        # Use a primitive element in the binary field to have just one cycle.
        f=ell-2;L=1<<f
        for val in range(1,L,2):
            x=1;chain=[]
            while True:
                chain.append(x)
                x=(2*x)%L^(val if x>=L//2 else 0)
                if x==1:break
            if len(chain)==L-1:break
        assert len(chain)==L-1
        for j,(x,y) in enumerate(zip(chain,chain[1:])):
            a=2*(x^y)+(j%2)
            path([a,2*(L+x),2*(L+y)+1,a^1])
        used={x^N for typ,w in out for x in w}
        for a in sorted(set(range(2,N))-used):path([a])
    if d==3:
        groups,left=spread(ell-2)
        for line in groups:
            for w in [[4,8,12,5,11,14],[9,6,13,10,7,15]]:
                path([4*line[(x//4)-1]+x%4 for x in w])
        for u in left:
            for a in range(4):path([4*u+a])
        path([3])
    if d==4:
        # A six-point set in the quotient lifts to 4 cycles and 12 paths.
        groups,left=spread(ell-3-2-1)
        def w(x,b,u):return (x<<3)^(b<<2)^u
        for line in groups:
            for z in range(4):
                cyc(lay([w(line[0],0,z),w(line[1],0,phi(z,2)),w(line[2],0,z^phi(z,2))],3,(0,1,2),C4))
            for j in range(3):
                a=(j+1)%3;b=(j+2)%3
                # One pair of direction i+1 in each coset, plus its complementary pair.
                def two(i,flip):
                    h=i+1
                    c=next(x for x in (1,2,3) if x!=h) if flip else 0
                    return [w(line[i],1,c),w(line[i],1,c^h)]
                for ia,x in enumerate(two(a,0)):
                    for ib,y in enumerate(two(b,1)):
                        masks=[v^(7 if ia!=ib and h%3!=1 else 0) for h,v in enumerate(P4[j])]
                        path(lay([x^y,x,y],3,(1,2,0),masks))
        used={x^N for typ,v in out for x in v}
        for i in sorted(set(range(N))-{0,1,2,4}-used):path([i])
    if d==5:
        h=ell-3
        if h%2==0:
            groups=[[1,2,3]]+list(lines(h,2))
        else:groups=list(lines(h,3))
        for t in groups:
            for p,word in P5:cyc(lay(t,3,p,word))
        if h%2:
            for t,(p,word) in zip([[1,2,3],[1,4,5],[2,4,6],[3,5,6]],F5):
                cyc(lay(t,3,p,word))
            for a in range(4):path([56+a,60+phi(a,2)])
        cyc([5,6,7])
    return out

def check(m,d,components):
    N=1<<(m-1)
    miss={N+a for a in ([0,1,2,4] if d==4 else range(d))}
    labels=[a for typ,w in components for a in w]
    assert set(labels)==set(range(N,2*N))-miss and len(labels)==N-d
    wedges=set(); n=0; short=set()
    for typ,E in components:
        l=len(E);n+=l+(typ=='P')
        assert typ in ('C','P') and l>0 and (typ!='C' or l in (3,9,12))
        for i in range(l if typ=='C' else l-1):
            h=E[i]^E[(i+1)%l]
            assert h and h not in wedges,(d,E,i,h)
            wedges.add(h)
        for i in range(l if typ=='C' else l-2):
            h=E[i]^E[(i+1)%l]^E[(i+2)%l]
            assert h in miss,(m,d,E,h)
        if typ=='C' and l==3:
            assert h not in short;short.add(h)
    return dict(m=m,d=d,n=n,hits=len(labels),wedges=len(wedges),components=dict(sorted(Counter(t+str(len(v)) for t,v in components).items())))
if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    results=[]
    for m in range(11,16):
        for d in range(6):
            row=check(m,d,template(m,d))
            print(row,flush=True);results.append(row)
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=1)+'\n',encoding='utf8')
