"""Finite witnesses for the small-extension theorem. Python 3.10+, NumPy.
The saved examples are inputs to an independent, exact audit."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from random import Random
from math import comb
import numpy as np
import json
root=Path(__file__).resolve().parent
rng=Random(961216)
def syn(n,r,q):
    a=1<<r
    if not q:
        return [(v,0) for v in rng.sample(range(1,a),n)]
    # The X columns start with the identity. Complete the alternating
    # matrix of their tail by the strictly lower part of the first r Z's.
    used={0}|{1<<i for i in range(r)}
    rest=[];h=[0]*r
    for i in range(n-r):
        while True:
            v,w=rng.randrange(a),rng.randrange(a)
            if not ({v,w,v^w}&used):break
        used.update([v,w,v^w]);rest.append((v,w))
        for j in range(r):
            if (v>>j)&1:h[j]^=w
            if (w>>j)&1:h[j]^=v
    head=[]
    for i in range(r):
        v=1<<i
        low=sum((((h[i]>>j)&1)^((head[j][1]>>i)&1))<<j for j in range(i))
        for z in range(15):
            w=low^(rng.randrange(1<<(r-i))<<i)
            if not ({w,v^w}&used):break
        else:return []
        used.update((w,v^w));head.append((v,w))
    return head+rest
def cpu3(n,r):
    # All weight <=3 syndromes must be distinct. Extend one column at a time.
    a=[1<<i for i in range(r)]
    cols=np.array(a,dtype=np.int32)
    one=np.array([0]+a,dtype=np.int32)
    two=np.array([0]+a+[x^y for x,y in combinations(a,2)],dtype=np.int32)
    three=np.concatenate([two,np.array([x^y^z for x,y,z in combinations(a,3)],dtype=np.int32)])
    occ=np.zeros(1<<r,dtype=bool);occ[three]=True
    for i in range(r,n):
        for _ in range(3500):
            v=rng.randrange(1<<r)
            if not np.any(occ[two^v]):break
        else:return []
        occ[two^v]=True
        three=np.concatenate([three,two^v])
        two=np.concatenate([two,one^v]);one=np.append(one,np.int32(v))
        a.append(v)
    return [(v,0) for v in a]
def solve(rows,m):
    piv={}
    for a,y in rows:
        v=(a<<1)^y
        while v:
            k=v.bit_length()-1
            if k==0:raise ValueError()
            if k not in piv:piv[k]=v;break
            v^=piv[k]
    x=0
    for k in sorted(piv):
        if (piv[k]&(2*x+1)).bit_count()%2:x^=1<<(k-1)
    return x
def rank(items):
    piv={}
    for v in items:
        while v:
            b=v.bit_length()
            if b in piv:v^=piv[b]
            else:piv[b]=v;break
    return len(piv)
def plan(h,edges,R):
    # Requiring a connected spanning graph containing an odd cycle.
    slots=list(edges)
    for attempt in range(36):
        assign={};pools={ij:list(vals) for ij,vals in edges.items()}
        def put(ij,k):
            v=pools[ij].pop();assign[v]=k
        def find(i):
            while grp[i]!=i:i=grp[i]
            return i
        for c in range(R):
            grp=list(range(h));adj=[[] for i in grp]
            def order(k):return len(pools[k])+rng.random()*(.65 if attempt%2==0 else 1.7)
            for ij in sorted(slots,key=order,reverse=True):
                i,j=ij
                if pools[ij] and find(i)!=find(j):
                    put(ij,c);grp[find(i)]=find(j);adj[i].append(j);adj[j].append(i)
            if len({find(i) for i in grp})>1:break
            b=[-1]*h;b[0]=0;queue=[0]
            for i in queue:
                for j in adj[i]:
                    if b[j]<0:b[j]=1-b[i];queue.append(j)
            if not c:
                phase=b
                continue
            choices=[ij for ij in slots if pools[ij] and b[ij[0]]==b[ij[1]]]
            if not choices:break
            put(max(choices,key=order),c)
        else:
            for vals in pools.values():
                for v in vals:assign[v]=rng.randrange(1,R)
            return phase,assign
    return None
def folded(edges,n):
    # Three vertices. A nonzero tag needs every side, tag zero exactly two.
    F=np.array([[(v>>i)&1 for i in range(n)] for vals in edges.values() for v in vals],dtype=np.int16)
    offsets=np.cumsum([0]+list(map(len,edges.values())))
    for it in range(16):
        bits=np.array([[rng.randrange(8) for i in range(n)] for _ in range(1500)],dtype=np.uint8)
        v=np.zeros((len(bits),len(F)),dtype=np.uint8)
        for i in range(n):
            v ^= (bits[:,i:i+1]*F[:,i].astype(np.uint8))
        res=np.bitwise_or.reduceat(np.left_shift(np.uint8(1),v),offsets[:-1],axis=1)
        ok=np.flatnonzero((np.min(res,axis=1)>=254)&(np.sum(res==255,axis=1)==2))
        if len(ok):
            j=ok[0]
            i1,i2=list(edges)[list(res[j]).index(254)]
            return [int(i not in (i1,i2)) for i in range(3)], [sum(1<<i for i,x in enumerate(bits[j]) if x>>k&1) for k in range(3)]
    return None
def test(C,n,r,q,t,lo,hi):
    if not C:return
    I=(1<<n)-1
    V=[(a,1<<i,i) for i,(a,b) in enumerate(C)]
    if q:V+=[(b,1<<(n+i),i) for i,(a,b) in enumerate(C)]+[(a^b,(1<<i)|(1<<(n+i)),i) for i,(a,b) in enumerate(C)]
    if t==1:
        single={x:e for x,e,i in V};small=[(0,0)]+list(single.items())
    else:
        small=[(0,0)]
        for a,e,i in V:small.extend([(u^a,v^e) for u,v in small if v.bit_count()<t])
    sm=dict(small)
    assert len(sm)==len(small)
    x=np.zeros(1<<r,dtype=np.int64)
    x[list(sm)]=1
    for j in range(2):
        for i in range(r):
            b=x.reshape(-1,2,1<<i)
            y=b[:,0,:].copy();b[:,0,:]+=b[:,1,:];b[:,1,:]=y-b[:,1,:]
        if not j:x*=x
    occ=x>0
    H=list(map(int,np.flatnonzero(~occ)));h=len(H)
    if not lo<=h<=hi:return
    if len({H[i]^H[j] for i,j in combinations(range(h),2)}|set(H))!=comb(h,2)+h:return
    edges={(i,j):sorted({e^sm[d^u] for u,e in small if d^u in sm}) for i,j in combinations(range(h),2) for d in [H[i]^H[j]]}
    allE=[v for lst in edges.values() for v in lst]
    if t==1 and rank(allE)!=len(allE):return
    active=0
    for v in allE:active|=(v&I)|(v>>n)
    if q and active.bit_count()>n-2*r:return
    A=[sum(((a>>j&1)<<i)|((b>>j&1)<<(n+i)) for i,(a,b) in enumerate(C)) for j in range(r)]
    def dual(v):return (v>>n)|((v&I)<<n)
    try:
        P=[solve([(a & (I^active) if q else a, int(i==j)) for j,a in enumerate(A)],n) for i in range(r)]
    except ValueError:return
    if not q:P=[]
    dmax=max(sum(len(vs) for ij,vs in edges.items() if i in ij) for i in range(h))
    for l in reversed(range(1,8)):
        R=1<<l
        if R*h>1+len(allE) or R*h<=dmax+1:continue
        if t==3:
            if l!=3 or min(map(len,edges.values()))<7:continue
            yy=folded(edges,n)
            if not yy:continue
            phase,B=yy
            if rank(A+B)<r+l:continue
            return dict(n=n,t=t,kind='X',r=r,l=l,holes=H,phase=phase,E=len(allE),M=dmax,
                       A=[hex(v) for v in A],B=[hex(v) for v in B],P=[])
        z=plan(h,edges,R)
        if not z:continue
        phase,assign=z
        B=[]
        for j in range(l):
            req=[(v,(b>>j)&1) for v,b in assign.items()]
            if q:req+=[(dual(a),0) for a in A+B]+[(p,0) for p in P]
            try:u=solve(req,2*n)
            except ValueError:break
            B.append(u)
        if len(B)<l or rank(A+B)<r+l:continue
        return dict(n=n,t=t,kind='Pauli' if q else 'X',r=r,l=l,holes=H,phase=phase,E=len(allE),M=dmax,
                    A=[hex(v) for v in A],B=[hex(v) for v in B],P=[hex(v) for v in P])
def main():
    examples=[]
    for n,r,q,t,lo,hi in [(502,14,0,1,4,6),(245,15,1,1,4,6),(32,17,0,3,3,3)]:
        rng.seed(961216+int(n))
        for rep in range(2400):
            C=cpu3(n,r) if t==3 else syn(n,r,q)
            z=test(C,n,r,q,t,lo,hi)
            if z:
                z['trial']=rep+1; print({k:v for k,v in z.items() if k not in ('A','B','P')},flush=True)
                examples.append(z)
                (root/'sparse_examples.json').write_text(json.dumps(examples,indent=1)+'\n',encoding='utf8')
                break
        else:print('No result:',n,flush=True)
if __name__=='__main__':main()
