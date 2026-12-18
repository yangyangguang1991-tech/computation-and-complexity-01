from math import comb
def test(n,r,show=False):
 lo=(n-1)-15*(n*r//2-n)/((n-3)*(n-5)-15)
 hi=(n-1)*(n-3)/n+3*(n*r//2-1)/n # upper from radial
 # precise a: 1-a/(n-1)+3(h-1-a)/... >=0
 out=[]
 for a in range(n//2,int(hi)+2):
  if a%3 or a<lo:continue
  C=(n-8)*(a-n+1)+15*r//2-15
  if C<0 or C>3*(n*r//2-1-a)+3*(n+1): # C can exceed available, do not exclude if too large
   if C<0:continue
  C=min(C,3*(n*r//2-1-a))
  bound=n*(a+1)-2*a-C
  dp=[0]*(n+1)
  tree=[[]for i in dp]
  for k in range(2,n+1,2):
   L2=[(a+1-d+d*d+(k-1-d)*min(d,a+1-d-(n-k)//2),d) for d in range(1,min(k,r),2)]
   loss,d=max(L2)
   if k==2:loss=(a+3)/2
   if loss>dp[k]:dp[k]=loss;tree[k]=[(k,d,loss)]
   for i in range(2,k//2+1,2):
    if dp[k-i]+dp[i]>dp[k]:dp[k]=dp[k-i]+dp[i];tree[k]=tree[k-i]+tree[i]
  # Instead split whenever k>=n-4 and use extra for the tail.
  loss,role=max([(dp[i]+dp[n-i],tree[i]+tree[n-i]) for i in range(6,n//2+1,2)]+[(0,[])])
  for k in [n-4,n-2,n]:
   for d in range(1,min(r,k),2):
    ll=a+1-d+d*d+(k-1-d)*min(d,a+1-d-(n-k)//2)
    tail=0 if k==n else (2 if k==n-2 else 13)
    if ll+tail>loss:loss=ll+tail;role=[(k,d,ll),('tail',tail)]
  out.append((bound-loss,a,role,bound))
 if show:print(n,r,min(out) if out else '-')
 return min(out) if out else None
if __name__=='__main__':
 for n in (16,32,64,128):test(n,n-4,True)
