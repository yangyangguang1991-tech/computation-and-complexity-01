"""Independent exhaustive direction and low-degree kernel tests. NumPy, Python 3.10+.
GF(128) = GF(2)[z]/(z^7+z+1). Do not import the polynomial-basis field checker.
Main direction checks use the tensor product of this field with GF(8) or GF(16)."""
from pathlib import Path
from math import comb
from collections import Counter
from itertools import combinations
import numpy as np
import json
if not __debug__:raise RuntimeError('enable assertions')
def gf(s,mod):
    q=1<<s
    def mul(a,b):
        r=0
        while b:
            if b&1:r^=a
            b>>=1
            a<<=1
            if a>=q:a^=mod
        return r
    table=np.array([[mul(i,j) for i in range(q)] for j in range(q)],dtype=np.uint16)
    assert all(len(set(row))==q for row in table[1:])
    return table
F=gf(7,131)
reciprocal=[int(np.where(F[i]==1)[0][0]) for i in range(1,128)]
def multiply(a,b,degree):
    # a, b are arrays of coefficient vectors over GF(128)
    c=np.zeros((len(a),len(b),2*degree-1),dtype=np.uint16)
    for j in range(degree):
        for k in range(degree):
            c[:,:,j+k]^=F[a[:,j,None],b[:,k]]
    for j in range(2*degree-2,degree-1,-1):
        c[:,:,j-degree]^=c[:,:,j]
        c[:,:,j-degree+(1 if degree==3 else 3)]^=c[:,:,j]
    return pack(c[:,:,:degree])
def pack(c):
    return np.bitwise_or.reduce(c.astype(np.uint32)<<(np.arange(c.shape[-1],dtype=np.uint32)*7),axis=-1)
def check_all(H,A,B):
    # H lists the 2-bit coordinates. Compute the four maximal minors in
    # triples with indices i<j<k. Equal h gives the last two minors.
    m=len(H)
    h=H.astype(np.uint32)
    ab=(h[None,:]!=h[:,None]).astype(np.uint32)
    assert set(H)<=set([1,2,3])
    a,b=pack(A),pack(B)
    mat=multiply(A,B,A.shape[1])
    wedge=mat^mat.T
    identical=(ab==0)&(a[None,:]==a[:,None])&(b[None,:]==b[:,None])
    assert np.count_nonzero(identical)==m
    j,k=np.triu_indices(m,1)
    # In an i,j,k triple use indices j and k with j>i.
    jj=j.astype(np.int32);kk=k.astype(np.int32)
    num=0
    for i in range(m-2):
        start=(i+1)*(2*m-i-2)//2
        j,k=jj[start:],kk[start:]
        assert j.min()==i+1
        u,v,w=ab[i,j],ab[i,k],ab[j,k]
        detA=u*a[k]^v*a[j]^w*a[i]
        detB=u*b[k]^v*b[j]^w*b[i]
        cand=(detA|detB)==0
        j,k=j[cand],k[cand]
        if len(j):
            x,y,z=wedge[i,j],wedge[i,k],wedge[j,k]
            p,q=h[k],h[j]
            detC=x*(p&1)^y*(q&1)^z*(h[i]&1)
            detD=x*(p>>1)^y*(q>>1)^z*(h[i]>>1)
            assert np.all(detC|detD)
        num+=len(cand)
    assert num==comb(m,3)
    return dict(directions=m,pairs=comb(m,2),triples=num)
def ordinary(s):
    deg=3 if s==6 else 4
    h=[];x=[];y=[]
    for l in range(1,128):
        k=reciprocal[l-1]
        for a,b,c in [(1,0,0),(1,0,1),(0,1,1),(0,1,0),(1,1,0),(1,1,1)]:
            h.append(a+2*b)
            if s==6:
                x.append([k*c,l*a,l*b])
                y.append([k*(1-c),l*b,l*(a^b)])
            else:
                r=F[l,l]
                x.append([k*c,l*a,l*b,0])
                y.append([(k*(1-c))^c,(l*b)^(r*a),(l*b)^(r*b),l*a])
    return check_all(np.array(h),np.array(x),np.array(y))
def extras():
    assert all(((i^j)*(i^k)*(j^k))!=0 for i,j,k in combinations(range(1,128),3))
    # Direct 3 by 3 determinants on the conic, over F_128.
    n=0
    for i,j,k in combinations(range(1,128),3):
        assert F[i,F[j,j]^F[k,k]]^F[j,F[k,k]^F[i,i]]^F[k,F[i,i]^F[j,j]]
        n+=1
    assert n==comb(127,3)
    assert n+comb(762,3)+762*comb(127,2)+127*comb(762,2)==comb(889,3)
    return dict(exceptional_triples=n,all_triples_including_mixed_by_projection=comb(889,3))
def s5():
    G=gf(3,11);vec=[]
    basis=('11110','10001','10011','10101','11001')
    mat=np.array([list(map(int,r)) for r in basis],dtype=int)
    assert np.array_equal((mat@mat.T)%2,np.eye(5,dtype=int)[[1,0,2,3,4]])
    for ell in range(1,8):
        a=int(np.where(G[ell]==1)[0][0])
        for j in range(5):
            r=mat[2:,j]
            vec.append((mat[0,j],(r[0]*a)^r[2],r[1]*a,r[2]*a))
    for a,b in combinations(vec,2):
        assert any(G[a[i],b[j]]^G[a[j],b[i]] for i,j in combinations(range(4),2))
    return dict(vectors=len(vec),pairs=comb(len(vec),2))
def rank_test():
    ans={}
    # Direct enumeration of the two sets of outputs for x and y.
    for deg,poly in enumerate([3,7,11,19,37,67,131,283],start=1):
        table=gf(deg,poly)
        n=1<<deg
        x=np.arange(n,dtype=np.int64)
        sq=table[x,x];four=table[sq,sq]
        cube=table[x,sq];fifth=table[x,four]
        labels=[]
        for a in range(n):
            h=(cube[a]^cube[x]^cube[x^a]).astype(np.int64)
            k=(fifth[a]^fifth[x]^fifth[x^a]).astype(np.int64)
            labels.append(h+n*k)
        A=[Counter((q^x).tolist()) for q in labels]
        B=[Counter((q^(n*x)).tolist()) for q in labels]
        C=Counter()
        for a in range(n):
            for b in range(n):
                z=sum(t*B[b].get(v,0) for v,t in A[a].items())
                assert z in (1,2,4,8)
                if not (a and b and (a^b)):assert z<=4
                C[z]+=1
        ans[deg]=dict(sorted(C.items()))
    return ans
if __name__=='__main__':
    result={'s5':s5(),'s6':ordinary(6),'s7':dict(**ordinary(7),**extras()),
            'kernel_cardinalities':rank_test()}
    print(result)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n',encoding='ascii')
