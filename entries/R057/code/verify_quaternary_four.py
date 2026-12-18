"""Check exact linear certificates for Schmidt rank eight, four exceptions on one side.
Run with Python >= 3.10, no external dependencies.
"""
from itertools import combinations_with_replacement,combinations
from collections import Counter
from pathlib import Path
from math import comb
import json
assert __debug__
V=range(16)
C=list(combinations_with_replacement(V,2))
size=int.bit_count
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
    return mat,rhs
def constraints2():
    mat,rhs=constraints()
    cindex={x:16+i for i,x in enumerate(C)}
    for i in range(15):
        j=15-i
        row=[comb(size(k),size(j)-1) if k&j==k else 0 for k in V]
        mat.append(row+[0]*len(C));rhs.append(comb(4,size(j)-1))
    for triple in [7,11,13,14]:
      for sign in [1,-1]:
        G=[i for i in V if size(i&triple)==(2 if sign==1 else 1)]
        E=[i for i in V if size(i&triple)==(3 if sign==1 else 0)]
        classes=sorted(set(i&triple for i in G))
        assert len(classes)==3
        for bits in range(1,8):
            a=[0]*152
            S=[i for i in G if (bits>>classes.index(i&triple))&1]
            for i in S:
                a[i]-=1
                for j in G:a[cindex[tuple(sorted((i,j)))]]+=1
            for i in E:
                for j in E:a[cindex[tuple(sorted((i,j)))]]+=6
            mat.append(a);rhs.append(6)
    return mat,rhs
def targets2(ray):
    def term(i,j):
        p={():1}
        for u in [i,j]:
            for b in range(4):
                q={}
                for key,v in p.items():
                    for h in range(5):
                        w=ray[h][b if (u>>b)&1 else 4]
                        if not w:continue
                        loc=tuple(sorted(key+(h,)))
                        q[loc]=q.get(loc,0)+w*v
                p=q
        return p
    terms={ij:term(*ij) for ij in C}
    for key in combinations_with_replacement(range(5),8):
        a=[terms[i,i].get(key,0) for i in V]
        data=[3*x for x in a]+[4*(1+(i!=j))*terms[i,j].get(key,0) for i,j in C]
        obj=7*sum(x*y for x,y in zip(target,a))+56*terms[0,15].get(key,0)
        yield key,data,obj
def shapes(L=3):
    a=[1]*5;p=[1,0,0,0,0];q=[1,1,0,0,0];r=[1,1,1,0,0];s=[1,1,1,1,0];z=[L,L,L,1,1];w=[L,L,L,L,1]
    m=[2*i+j for i,j in zip(q,w)];return [[a,p,q,z,m],[a,p,m,z,w],[z,p,q,r,w],[w,p,q,r,s]]

def sparse(mat):
    return [[(j,a) for j,a in enumerate(row) if a] for row in mat]
def valid(mat,rhs,w,b,den,values):
    assert type(den) is int and den>0
    used=set()
    lhs=[0]*152;out=0
    for i,a in values:
        assert type(i) is int and type(a) is int
        assert 0<=i<len(mat) and i not in used and a>=0
        used.add(i)
        for j,x in mat[i]:
            lhs[j]+=x*a
        out+=a*rhs[i]
    assert all(x>=den*y for x,y in zip(lhs,w)) and out==den*b
def check():
    path=Path(__file__).with_name("quaternary_four.json")
    if not path.exists():path=path.with_name("e27_53dual.json")
    dual=json.loads(path.read_bytes())
    mat,rhs=constraints2()
    assert len(mat)==len(rhs)==246 and all(len(row)==152 for row in mat)
    # Checking simultaneous complementation of all four designated slots.
    perm=[15-i for i in V]+[16+C.index((15-j,15-i)) for i,j in C]
    pool={(tuple(row),b) for row,b in zip(mat,rhs)}
    assert all((tuple(row[i] for i in perm),b) in pool for row,b in zip(mat,rhs))
    assert target==target[::-1]
    mat=sparse(mat)
    planes=[p for p in combinations(range(8),4) if p[0]^p[1]^p[2]^p[3]==0]
    for exc in planes:
        count=Counter(sum((i in p)<<j for j,i in enumerate(exc)) for p in planes)
        assert [count[i] for i in V]==target
    result=[]
    assert len(dual)==len(shapes())==4
    for rays,data in zip(shapes(),dual):
        jobs=list(targets2(rays))
        assert len(jobs)==len(data)==495
        for (key,w,b),(idx,den,values) in zip(jobs,data):
            assert list(key)==idx
            valid(mat,rhs,w,b,den,values)
        result.append(dict(rays=rays,monomials=len(jobs),
                           column_inequalities=152*len(jobs),max_den=max(d[1] for d in data)))
    return dict(status='ok',constraints=246,columns=152,families=result,planes=len(planes),complement=True)
if __name__=='__main__':
    print(json.dumps(check(),indent=2))