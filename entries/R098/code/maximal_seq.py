from maximal_graphscan import *
from collections import Counter
def seq(n,u,t,h):
 def rec(m,p,total,sub):
  if m==0:
   if total==0:yield tuple(sub)
   return
  for v in range(min(p,total),-1,-1):
   if v*m<total:return
   if v and v*max(0,h-v-1)>2*(n-1):continue
   yield from rec(m-1,v,total-v,sub+[v])
 for z in rec(n,u,t,[]):
  if z[0]+z[1]>u+2:continue
  if sum(x*x-x for x in z)>2*u*(u-1):continue
  yield z
def passes(x,y,t):
 for A,B in [(x,y),(y,x)]:
  for i,d in enumerate(A):
   if d==0:continue
   if B[d-1]<t-d:return False
   if sum(A[:i+1])>sum(min(j,i+1) for j in B):return False
   if sum(A[:i+1])>sum(min(j,i+1) for j in B if j>=t-d) and i==0:return False
   k=sum(1 for j in B if j+d>=t)
   if sum(B[k-d:k])-d>2*(len(A)-1):return False
   if sum(A[i:])>sum(min(j,len(A)-i) for j in B if j>=t-d):return False
   if sum(A[i:])>F(len(A)-i+k):return False
 return True
def run():
 n=32
 for B in [15,17,19]:
  for b in range(15,G(n,B)+1):
   t=next((s for s in range(2,min(B,b+1)+1) if rule(n,B,b,s)),None)
   if not t:continue
   lst=[]
   for a in range(2,B//2+1):
    c=B-a
    A=list(seq(a,c,b,t))
    H=list(seq(c,a,b,t))
    for x in A:
     for y in H:
      if passes(x,y,t):lst.append((x,y))
   print(B,b,t,len(lst),lst[:2])
if __name__=='__main__':run()
