from itertools import combinations
from collections import Counter
from functools import reduce
from operator import xor
for n in (6,7,8,9):
    a=[s for s in combinations(range(n),4)if reduce(xor,s)==0]
    print(n,len(a),sum(0 in s for s in a))
    if n==9:
        print(Counter(sum(i>=6 for i in s)for s in a))
        print(Counter(sum(i>=6 for i in s)for s in a if 0 in s))
for i in range(81):
    a,b,c,d=i//27,i//9%3,i//3%3,i%3
    e,k,h=3-a,20-4*a-b,14-a-b-c-d
    assert 2*e-k-2*h-d==4*a+3*b+2*c+d-42
    for x in range(4):
        assert a+b*x+c*x*x+d*x**3-(3+8*x+3*x*x)==e*(1-x)*(3*x-1)-k*x*(1-x)-h*x*x-d*x*x*(1-x)
        assert a+b*x+c*x*x+d*x**3-(2+4*x+x*x)==(2-a)*(1-x)*(2*x-1)-(10-3*a-b)*x*(1-x)-(7-a-b-c-d)*x*x-d*x*x*(1-x)
print("OK")