from itertools import combinations_with_replacement,product
from math import comb, factorial
def spectral(beta=.694,k=1,deg=5):
  masks=([1,3],[0,4])
  # product polynomial coeffs joined by subset cardinalities
  def partitions(n):
    result=[]
    for p in combinations_with_replacement(range(deg+1),n):
      a=[[1]+[0]*deg]+[[0]*(deg+1) for _ in range(n)]
      pmin=1
      pmax=0
      for j,r in enumerate(p):
        pf=[(beta**i)*comb(r,i)/(comb(deg,i)*factorial(i)) for i in range(deg+1)]
        neg=sum(x*(-1)**i for i,x in enumerate(pf))
        sinh=2*sum(pf[1::2])
        pmax=pmax*neg+pmin*sinh
        pmin*=neg
        pa=[[0]*(deg+1) for _ in range(n+1)]
        for h in range(j+1):
          for l,v in enumerate(a[h]):
            if v:
             for u,y in enumerate(pf[:deg-l+1]):
              pa[h][l+u]+=v*y*(-1)**u
              pa[h+1][l+u]+=v*y
        a=pa
      result.append((p,a,pmin,pmax))
    return result
  Y=partitions(5); mins=[]
  for I,x,w,z in partitions(3):
    for J,y,W,Z in Y:
      a=0
      for i in range(4):
        for j in range(1,deg+1,2):
          g=sum(x[i][l]*y[4-i][j-l] for l in range(j+1))
          a+=g*[.5,-1/6,1/6,-.5][i]*(k*.5 if j==1 else -1/(j-1))
      rhs=1+7*(.25*w+z/3)*W
      mins.append((rhs-a,I,J,rhs,a))
  print(beta,k,deg,min(mins),flush=True)
if __name__=='__main__':
 for d in [5,7]:
   spectral(deg=d)
