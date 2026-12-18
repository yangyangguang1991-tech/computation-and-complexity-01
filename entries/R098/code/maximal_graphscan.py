from functools import lru_cache
from math import log2
@lru_cache(None)
def F(n):
 return max([0]+[i+F(i)+F(n-i) for i in range(1,n//2+1)])
@lru_cache(None)
def G(n,u):
 g=n//2+1
 return min(F(2*u)//2,max([F(u)]+[2*u-j+G(n,u-j) for j in range(g,u+1,2)]))
def rule(n,B,b,s,Rmax=99999):
 m=n//2
 w=m*(m-1-B)+2*b
 if w<0 or (w and (n-w)*(n-3)>6*b):return False
 R=min(b-s+1,(3*B-2*s-2)//2,Rmax)
 if R<0:return False
 return (n+2-2*s)*(n-3)*(n-5)-R*(n-6)*(n-5)-30*(b-s+1-R)<=3*w*(n-5)
def scan(n):
 for B in range(3,n*2+1,2):
  b=G(n,B)
  t=next((s for s in range(2,B+1) if rule(n,B,b,s)),None)
  if t:
   print(B,b,t,'heavies at most',max([1]+[k for k in range(2,min(t//4+2,20)) if k*((t+1)//2)-k*(k-1)<=B]),'m',t/2)
if __name__=='__main__':
 for n in [32,64,128]:print('n',n);scan(n)
