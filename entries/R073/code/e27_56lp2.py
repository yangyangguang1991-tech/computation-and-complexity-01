import numpy as np
from itertools import combinations as comb,combinations_with_replacement as cwr
from scipy import sparse
from scipy.optimize import linprog
V=tuple(sum(1<<i for i in x)for x in comb(range(8),4));I={x:i for i,x in enumerate(V)}
F=tuple(x for x in V if np.bitwise_xor.reduce([j for j in range(8)if (x>>j)&1])==0)
C=list(cwr(V,2));S={t:i for i,t in enumerate(C)}
def w(i,j):return 70+S[(i,j) if I[i]<=I[j] else (j,i)]
def build(rec=6,op=1):
    rows=[];rhs=[]
    def add(t,b=0):rows.append(t);rhs.append(b)
    for j in range(256):
        n=j.bit_count()
        if n<=4:
            for vec in (V,[255^x for x in V]):
                add([(i,1)for i,x in enumerate(vec)if (x&j)==j],[14,7,3,1,1][n])
        if n==1:
            for i in V:
                for z in (0,j):add([(w(i,k),1)for k in V if k&j==z]+[(I[i],-1)])
        if n==3 and rec:
            for a in (j,0):
                sub=[i&j for i in V if (i&j).bit_count()==(1 if a==0 else 2)]
                sub=sorted(set(sub));G=[i for i in V if i&j in sub];E=[i for i in V if i&j==a]
                for m in range(1,8):
                    H=[i for i in G if m>>sub.index(i&j)&1]
                    add([(w(i,k),1)for i in H for k in G]+[(I[i],-1)for i in H]+[(w(i,k),rec)for i in E for k in E],rec)
    i,j,t=zip(*((k,j,val)for k,row in enumerate(rows) for j,val in row))
    return sparse.csr_matrix((t,(i,j)),shape=(len(rows),70+len(C))),np.array(rhs)
cols=tuple([(x,x) for x in V]+C+[(15,240)])
ct=np.array([[(i&((1<<k)-1)).bit_count()+(j&((1<<k)-1)).bit_count()for k in range(9)]for i,j in cols]).T
wt=np.array([3]*70+[4 if x==y else 8 for x,y in C])
def target(p):
    s=np.prod(np.maximum(0,ct[np.array(p)]-np.arange(8)[:,None]),axis=0)
    return wt*s[:-1],7*sum(s[I[i]] for i in F)+56*s[-1]
A,b=build(0)
def test(p,sample=False):
    t=target(p)
    row=sparse.hstack([A[:,:70],A[:,70:][:,t[0][70:]>0]],format='csr')
    c=np.concatenate([t[0][:70],t[0][70:][t[0][70:]>0]])
    ans=linprog(-c,A_ub=row,b_ub=b,method='highs-ds',options={'time_limit':1.0})
    if not ans.success:return (-1,-1)
    if sample:
        print('target',t[-1],-ans.fun,'dual',np.count_nonzero(ans.ineqlin.marginals))
    if -ans.fun>t[1]+1e-6:return (-ans.fun-t[1],t[1])
if __name__=='__main__':
    import sys,random
    pfx=[p for p in cwr(range(1,9),8) if p[0]>=1 and p[-1]==8 and target(p)[1]>0]
    print('count',len(pfx),'shape',A.shape,flush=True)
    random.Random(2).shuffle(pfx)
    for k,p in enumerate(pfx[:int(sys.argv[1])]):
        r=test(p)
        if r: print('bad',''.join(map(str,p)),r[0],r[1],flush=True)
        if k%100==0:print(k,flush=True)