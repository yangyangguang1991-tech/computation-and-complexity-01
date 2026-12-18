from fractions import Fraction as F
def tab(n=36):
 a,b,v,u=map(F,(10,9,4,1))
 for r in range(4,n+4):
    yield r,a,b,v,u
    x=(r+1)**2
    a,b,v,u=(a*x+b-64)/(x+a-20), x*b/(x+a-20), (64-b)/(20-a), b/(a-v)

def fit(values,p,q):
    mat=[[F(t**i) for i in range(p+1)]+[-v*t**i for i in range(q)]+[v*t**q] for t,v in values]
    k=p+q+1
    for i in range(k):
        j=next((j for j in range(i,len(mat)) if mat[j][i]),None)
        if j is None:return None
        mat[i],mat[j]=mat[j],mat[i]
        mat[i]=[m/mat[i][i] for m in mat[i]]
        for j,row in enumerate(mat):
            if i!=j and row[i]:mat[j]=[m-row[i]*n for m,n in zip(row,mat[i])]
    if any(row[-1] for row in mat[k:]):return None
    return [row[-1] for row in mat[:k]]+[F(1)]
from math import lcm
for idx in range(1,5):
 for d in range(10):
    out=fit([(row[0],row[idx]) for row in tab()],d,d)
    if out:
        L=lcm(*(x.denominator for x in out))
        print(idx,d,[int(x*L) for x in out])
        break
