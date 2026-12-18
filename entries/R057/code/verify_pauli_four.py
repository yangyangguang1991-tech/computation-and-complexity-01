"""Independent exact dual checker for the four four-exception families."""
from pathlib import Path
from itertools import combinations_with_replacement, combinations
from math import comb
from collections import Counter
import json
assert __debug__

def pos(v):
    # a+b sqrt(3) >= 0, without floating point
    a,b=v
    if b>=0: return a>=0 or 3*b*b>=a*a
    return a>0 and a*a>=3*b*b

def plus(x,y): return (x[0]+y[0],x[1]+y[1])
def times(x,y): return (x[0]*y[0]+3*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def scale(s,x): return (s*x[0],s*x[1])
def dot(v,c):
    a,b=0,0
    for (x,y),w in zip(v,c):
        a+=w*x;b+=w*y
    return a,b
V=range(16)
C=list(combinations_with_replacement(V,2))
def size(s): return s.bit_count()
target=[[1,0,2,0,1][size(i)] for i in V]
def constraints():
    mat=[];rhs=[]
    for i in range(15):
        row=[comb(4-size(j),3-size(i)) if i&j==i else 0 for j in V]
        mat.append(row+[0]*len(C));rhs.append(comb(4,3-size(i)))
    for i in V:
        for k in range(4):
            for u in range(2):
                row=[0]*16;row[i]=-1
                row.extend(int(i in t and ((sum(t)-i)>>k)&1==u) for t in C)
                mat.append(row);rhs.append(0)
    for i in V:
        mat.append([int(i&j==j) for j in V]+[0]*len(C))
        rhs.append([1,1,3,7,14][size(i)])
    for i in V:
        mat.append([int(i&j==i) for j in V]+[0]*len(C))
        rhs.append([14,7,3,1,1][size(i)])
    assert len(mat)==175 and all(len(r)==152 for r in mat)
    return mat,rhs
def terms(i,j,sign,mid):
    # In homogeneous coordinates the midpoint vertex can be multiplied by 2.
    p={(): (1,0)}
    for mask in [i,j]:
        for bit in range(4):
            q={}
            for k,v in p.items():
                for h in range(5):
                    key=tuple(sorted(k+(h,)))
                    def entry(s):
                        return (2,sign) if (mask>>bit)&1 and s>bit else (1,0)
                    w=plus(entry(2),entry(4)) if h==mid else entry(h)
                    q[key]=plus(q.get(key,(0,0)),times(v,w))
            p=q
    return p
def targets(sign,mid):
    p={t:terms(*t,sign,mid) for t in C}
    for key in combinations_with_replacement(range(5),8):
        diag=[p[i,i][key] for i in V]
        w=[scale(3,v) for v in diag]+[scale(4 if i==j else 8,p[i,j][key]) for i,j in C]
        b=plus(scale(7,dot(diag,target)),scale(56,p[0,15][key]))
        yield key,w,b
def valid(mat,rhs,w,b,den,values):
    assert type(den) is int and den>0
    used=set()
    aa=[0]*152;cc=[0]*152;tot1=tot2=0
    for i,a,c in values:
        assert all(type(v) is int for v in (i,a,c))
        assert 0<=i<175 and i not in used and pos((a,c)),(i,a,c)
        used.add(i)
        for j,x in mat[i]:
            aa[j]+=x*a;cc[j]+=x*c
        tot1+=a*rhs[i];tot2+=c*rhs[i]
    for j,(a,c) in enumerate(w):
        assert pos((aa[j]-den*a,cc[j]-den*c)), (j,aa[j]-den*a,cc[j]-den*c)
    assert (tot1,tot2)==scale(den,b)
def sparse(mat):
    return [[(i,v) for i,v in enumerate(row) if v] for row in mat]
def check():
    file=Path(__file__).with_name("pauli_four.json")
    if not file.exists():file=file.with_name("scan52_four.json")
    dual=json.loads(file.read_bytes())
    mat,rhs=constraints();mat=sparse(mat)
    planes=[p for p in combinations(range(8),4) if p[0]^p[1]^p[2]^p[3]==0]
    for exc in planes:
        count=Counter(sum((i in p)<<j for j,i in enumerate(exc)) for p in planes)
        assert [count[i] for i in V]==target
    result=[]
    for sign in [-1,1]:
        for mid in (2,4):
            jobs=list(targets(sign,mid));data=dual[str((sign,mid))]
            assert len(jobs)==len(data)==495
            for (key,w,b),(idx,den,values) in zip(jobs,data):
                assert list(key)==idx
                valid(mat,rhs,w,b,den,values)
            result.append(dict(endpoint=[2,sign],mid=mid,monomials=len(jobs),
                          column_inequalities=152*len(jobs),max_den=max(d[1] for d in data)))
    return dict(status='ok',basis='1,sqrt(3)',constraints=175,columns=152,
                families=result,planes=len(planes))
if __name__=='__main__':
    print(json.dumps(check(),indent=2))
