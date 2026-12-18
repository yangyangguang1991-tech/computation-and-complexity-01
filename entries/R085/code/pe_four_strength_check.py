from fractions import Fraction as F
from math import isqrt

S = 10**12
Y = F('0.08465')  # five times the claimed bound

def up(x):
    return F(-(-x*S // 1), S)

def root(x):
    assert x >= 0
    return F(isqrt(x*S*S // 1)+1, S)

def excluded(i):
    g, u, R = F(i,10000), F(i+1,10000), F(1)
    for _ in range(11):
        C = 1+g*g*R*R
        D = 9*(2*g-g*g)-C
        assert D > 0
        Z = up(8*C/D)
        if Z < 16:
            return True
        Q = up((Z-8+root((Z-8)**2-4*Z))/(2*Z))
        assert F(1,4) <= Q < 1
        t = min(F(3,5), root((Z-16)*Q/25))
        L = max(F(0), 1-Q-root((Z-16)/100))
        a, b, c = u+Y*L/(1+R), Y*t, Y-u
        disc = b*b-4*a*c
        if disc <= 0:
            return True
        R = min(R, up((b+root(disc))/(2*a)))
    if Z > 19:
        return False
    H = 2*(Z-1/Q)-9
    assert H >= 9
    det = min(F(2,9), (1-4/H)*4/H)/(H-1)
    loss = (1-u*(1+R))**2*((1-R)/(1+R))**2*10*det/8
    return 2*g-g*g > (1+u*u*R*R*Q)/6-loss

if not __debug__:
    raise RuntimeError('Run without -O')
for i in range(750,1000):
    assert excluded(i), i
print('250 rational intervals excluded')
for j,ub in enumerate(['6.74','6.74','6.51','6.10','5.60']):
    A=F('0.057191')*17/(16*F('.00958')*(1+16*F(j,10)**2/9))
    B=4*(1-F(j+1,10))
    assert (2*A+B-F(ub))**2<4*A*B
