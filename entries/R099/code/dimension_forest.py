"""Independent numerical cross-check of the forest charging argument.
Check every possible integer minimum shell size in the stated range. For
a proposed maximum component size, dynamic programming upper bounds the
loss of smaller components without using the chord estimate in the proof."""
from pathlib import Path
from fractions import Fraction as Q
import json
def test(n):
    h=n*(n-4)//2
    results=[]
    for a in range(n//2,5*(n-4)//2+1):
        # Q4 is the number of four-position holes. Multiply the radial
        # inequality by (n-1)(n-3)(n-5) and solve for its largest possible value.
        upper=((a-n+1)*(n-3)*(n-5)+15*(h-1-a))//(3*n)
        if upper<0:continue
        upper=min(upper,h-1-a)
        maximum=0
        # Store twice every loss; the two-vertex component has weight 3/2.
        dp=[0]*(n+1)
        for k in range(2,n-5,2):
            if a<k-1+(n-k)//2:break
            l=(a+3 if k==2 else 2*(a+1+(k-2)*(k-1)))
            for j in range(k,n+1,2):
                dp[j]=max(dp[j],l+dp[j-k])
        maximum=dp[n]
        for t in (0,2,4):
            k=n-t
            if a<k-1+t//2:continue
            extra={0:0,2:2,4:13}[t]
            for d in range(1,min(k,n-4),2):
                # Sum of parent degrees in a spanning tree through all root edges.
                charge=d*d+(k-1-d)*min(d,a+1-d)
                maximum=max(maximum,2*(a+1-d+charge+extra))
        slack=Q(2*(n*(a+1)-2*a-3*upper)-maximum,2)
        assert slack>0,(n,a,maximum,slack)
        results.append((slack,a))
    delta,arg=min(results)
    return dict(n=n,tests=len(results),slack=str(delta),argmin=arg)
def run():
    return dict(passed=True,checks=[test(n)for n in [16,32,64,128,256,512]])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled')
    o=run()
    print(o)
    Path(__file__).with_suffix('.json').write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
