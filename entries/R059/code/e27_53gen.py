from e27_53check import *
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from fractions import Fraction
from math import lcm
rows,rhs=constraints2();A=np.array(rows);mat=sparse(rows)
def solve(w,goal):
    P=np.array(w)
    rel=max(1,max(P)/5000)
    ans=linprog(-P/rel,A_ub=A,b_ub=rhs,method='highs-ds')
    assert ans.success
    assert abs(ans.fun*rel+goal)<1e-5, (ans.fun*rel+goal)
    vals=-ans.ineqlin.marginals
    active=np.where(vals>1e-8)[0].tolist()
    tight=np.where(np.abs(vals@A-P/rel)<1e-7)[0].tolist()
    n=len(active)
    _,_,piv=qr(A[active][:,tight],pivoting=True,mode='economic')
    chosen=np.array(tight)[piv[:n]]
    a=A[active][:,chosen].T
    approx=np.linalg.solve(a,P[chosen])
    for denlim in (60,500,3000):
        exact=[Fraction(float(x)).limit_denominator(denlim) for x in approx]
        den=lcm(*(v.denominator for v in exact))
        coeff=[[i,int(u*den)] for i,u in zip(active,exact)]
        try:valid(mat,rhs,w,goal,den,coeff);return den,coeff
        except AssertionError:pass
    eq=[[Fraction(int(v)) for v in row] for row in np.column_stack([a,P[chosen]])]
    for j in range(n):
        k=next(i for i in range(j,n) if eq[i][j]!=0)
        eq[j],eq[k]=eq[k],eq[j]
        v=eq[j][j];eq[j]=[u/v for u in eq[j]]
        for k in range(n):
            if j!=k and eq[k][j]:
                v=eq[k][j];eq[k]=[u-v*r for u,r in zip(eq[k],eq[j])]
    den=lcm(*(row[-1].denominator for row in eq))
    coeff=[[i,int(row[-1]*den)] for i,row in zip(active,eq)]
    valid(mat,rhs,w,goal,den,coeff)
    return den,coeff
allcases=[]
for idx,rays in enumerate(shapes()):
    cases=[]
    for key,w,b in targets2(rays):
        try:den,coeff=solve(w,b)
        except:
            print('failed',idx,key,flush=True)
            raise
        cases.append([list(key),den,coeff])
    allcases.append(cases)
    print('done',idx,len(cases),flush=True)
Path('work/e27_53dual.json').write_text(json.dumps(allcases,separators=(',',':')))
print(check())