"""Rational checks for the four-guess example. Run python -I -B pe_feedback_verify.py."""
from fractions import Fraction as Q
import json


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def common(c1, c2, d, r):
    check(0 < c1 < d < c2 < 1 and 2*r == d*(1+r*r) and 0 < r < 1, 'parameters')
    C = 1/(2/(1-r*c1)+2/(1-r*c2))
    p = [C/(1-r*c) for c in (c1,c1,c2,c2)]
    T = 2*C/(1-r*r)
    check(sum(p)==1 and T>max(p), 'normalization')
    heights = [(c-d)/(1-d*c) for c in (c1,c2)]
    check(heights[0]<0<heights[1], 'opposite signs')
    for i,c in enumerate((c1,c2)):
        b=p[2*i]
        check((b*c-r*T)/(T-b)==heights[i], 'kernel height')
        check((T-b)**2==b*b+(r*T)**2-2*b*r*T*c, 'dual equality')
        check(b*b*(1-c*c)==(T-b)**2*(1-heights[i]**2), 'transverse coordinate')
    gain=heights[1]/(heights[1]-heights[0])
    return p,T,[gain/2,gain/2,(1-gain)/2,(1-gain)/2]


A,B,d,r=Q(3,5),Q(4,5),Q(20,29),Q(2,5)
p,T,weights=common(A,B,d,r)
check(p==[Q(j,72) for j in (17,17,19,19)] and T==Q(323,756), 'rational case')
check(weights==[Q(j,882) for j in (272,272,169,169)], 'measurement weights')
s0=Q(4,5);s1=Q(3,5)
z=[0,0,1]
states=[[0,-s0,A],[0,s0,A],[s1,0,B],[-s1,0,B]]
directions=[[Q(pi*x-r*T*t,T-pi) for x,t in zip(v,z)] for v,pi in zip(states,p)]
check(all(dot(y,y)==1 for y in states+directions), 'Bloch lengths')
check(all(dot(weights,v)==0 for v in zip(*directions)), 'POVM')
check(sum(pi*m*(1+dot(v,y)) for pi,m,v,y in zip(p,weights,states,directions))==T, 'success')
w=[Q(j,58) for j in (16,16,13,13)]
check(sum(w)==1 and sum((w[i]*states[i][2] for i in range(4)))==d, 'rotational average')
check((1-d*d)==Q(21,29)**2 and (1+Q(21,29))/sum(x/y for x,y in zip(w,p))==T, 'value')
for c,pi in ((A,p[0]),(B,p[2])):
    check(T/pi==(50-20*c)/21, 'tangent endpoints')
check((50-20*d)/21==1+Q(21,29) and d/Q(21,29)==Q(20,21), 'tangent')
check(min(s0**2,s1**2)/2==Q(9,50), 'imbalance coefficient')
a=Q(1,50);b=Q(20,21)*Q(9,50)
floor=(a*b/(a+b))*Q(13,29)**2*min(p)
check(floor==Q(2873,3380820) and floor>Q(1,1200), 'loss')
q=[Q(j,72000) for j in (17001,16999,19001,18999)]
variation=sum(abs(x-y) for x,y in zip(q,p))/2
check(sum(q)==1 and len(set(q))==4 and variation==Q(1,36000), 'perturbed prior')
drift=variation+p[3]/1000
check(2*drift==Q(7,12000) and Q(1,1200)-2*drift==Q(1,4000), 'stability')
for j in range(1,31):
    e=Q(1,10**j)
    v,score,m=common(d-e,d+e,d,r)
    check(0<max(v)-min(v)<e and sum(m)==1,'small perturbation')
print(json.dumps({
    'status':'pass',
    'arithmetic':'integers and rational numbers',
    'success':str(T),
    'priors':list(map(str,p)),
    'measurement_weights':list(map(str,weights)),
    'bloch_directions':[list(map(str,y)) for y in directions],
    'simplex_maximizer':list(map(str,w)),
    'three_label_loss_lower':str(floor),
    'strict_independent_example_loss':'1/4000',
    'near_uniform_checks':30
},indent=2,sort_keys=True))
