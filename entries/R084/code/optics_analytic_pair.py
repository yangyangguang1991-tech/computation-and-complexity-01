"""Verify two Gaussian Hermite profiles with weighted column norms < 1.

Run python -I -B optics_analytic_pair.py. No external libraries are needed.
Pairs (m,a) stand for (a/C)*exp(x^2/4)*1_{t>=x}, x=m/D.
The two step functions are normalized by their respective Gaussian means.
Only integers and outward rational bounds enter this check.
A floating point cutting-plane search suggested the candidate.
"""
from fractions import Fraction as F
from math import isqrt
import json

D, C = 1000, 10**10
M = 238000
P = F('0.31')
FIRST = [
    (1100, 17547324177096),
    (1102, -622493280616),
    (1106, -26645038984924),
    (1113, 9459879270930),
    (1150, -11894040399),
    (1170, 83007932442),
    (1195, 224594273284),
    (1225, -63202390878),
    (1260, 47939998096),
    (1300, -77937938598),
    (1350, 52649318099),
    (1410, 22572348260),
    (1480, -39325562944),
    (1560, 55557799491),
    (1650, -198514876976),
    (1750, 243939778906),
    (1860, -80204134661),
    (1980, 9036041876),
    (2120, -7006190390),
    (2260, -2973235334),
    (2400, 4304742722),
    (2540, 3756883181),
    (2680, -7226694320),
    (2820, 4235836706),
    (2960, -1800455056),
    (3100, 753960227),
    (3240, 1208704474),
    (3380, 8946021),
    (3520, 852312739),
    (3660, -605244548),
    (3800, 509472934),
    (3940, 3065654797),
    (4080, -3081889868),
    (4220, 5097400559),
    (4360, 1715721773),
    (4500, -3821316177),
    (4640, 5012376374),
    (4780, -4535828234),
    (4920, 1773356229),
    (5060, 3200967328),
    (5200, -15341370328),
    (5340, 14103194323),
    (5480, 1953311709),
    (5620, -3156576365),
    (5760, -7118642303),
    (5900, -3859133883),
    (6040, 12239911040),
    (6180, -4300694582),
    (6320, -3931081032),
    (6460, 15525541834),
    (6600, -15467463218),
    (6740, 217837093),
    (6880, -4046393329),
    (7020, 13737113092),
    (7160, -1738167858),
    (7300, -5859658982),
    (7440, -1031867538),
    (7580, 2356331324)
]
SECOND = [
    (1405, 31219138436365),
    (1407, -16783403956896),
    (1411, -24521753506666),
    (1418, 9480651603916),
    (1428, 34392393489),
    (1440, 379104520147),
    (1475, 120698578029),
    (1500, -140447848107),
    (1530, 170466342296),
    (1605, 43700413734),
    (1655, -11697704407),
    (1715, 837531668),
    (1785, 9828126647),
    (1865, -5712259571),
    (1955, 15065172727),
    (2055, -7902075524),
    (2165, -887373375),
    (2285, 1718761596),
    (2425, 1162327935),
    (2565, -1065473822),
    (2705, -259423804),
    (2845, 83222976),
    (2985, 1391890226),
    (3125, -1597366483),
    (3265, 2048783134),
    (3405, 595900641),
    (3545, -2189252519),
    (3685, 883705049),
    (3825, -269896814),
    (3965, -3301054770),
    (4105, 2754862395),
    (4245, -2256489662),
    (4385, 62494129),
    (4525, 3943126656),
    (4665, -4337888116),
    (4805, 3765801823),
    (4945, 1402524371),
    (5085, -3424607362),
    (5225, 288057576),
    (5365, 1996078878),
    (5505, 4780587362),
    (5645, -4533969258),
    (5785, 398431148),
    (5925, 284037420),
    (6065, -96199125),
    (6205, -11683176982),
    (6345, 19589183892),
    (6485, -4193201356),
    (6625, -3092375795),
    (6765, -7021110198),
    (6905, 2671309381),
    (7045, 9119970580),
    (7185, -6709381829),
    (7325, 1952834211),
    (7465, -1805739338),
    (7605, 1304804166),
    (7745, -489196916),
    (7885, 26285924)
]
# Q for scalar quadrature, B for the normalized Hermite recurrence.
Q, B = 10**140, 10**28
ONE = (Q, Q)


def check(test, reason):
    if not test:
        raise ArithmeticError(reason)


def up(n, d):
    return -(-n//d)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mul(x, y):
    a, b = x
    c, d = y
    w = (a*c, a*d, b*c, b*d)
    return min(w)//Q, up(max(w), Q)


def rat(x, n, d=1):
    a, b = x[0]*n, x[1]*n
    return min(a, b)//d, up(max(a, b), d)


def inverse(x):
    check(x[0]>0, 'division')
    return Q*Q//x[1], up(Q*Q, x[0])


def atan(q, m):
    return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(m+1))


def norm():
    # Machin's identity and alternating bounds.
    pi_l = 16*atan(5,109)-4*atan(239,36)
    pi_h = 16*atan(5,110)-4*atan(239,35)
    return isqrt(Q*Q//(2*pi_h)), isqrt(Q*Q//(2*pi_l))+1


PHI0 = norm()


def exp_integral(u, d):
    # Return exp(-u/d) and integral_{0..1} exp(-t^2 u/d) dt.
    # Consecutive alternating sums bracket the answer after term 500.
    check(0 <= u <= 72*d, 'Taylor range')
    t = e = h = ONE
    for j in range(1, 502):
        t = rat(t, -u, d*j)
        if j == 501:
            return (e[0]+t[0], e[1]), (h[0]+t[0]//(2*j+1), h[1])
        e = add(e, t)
        h = add(h, rat(t, 1, 2*j+1))


def scalar(m):
    e, _ = exp_integral(m*m, 4*D*D)
    _, u = exp_integral(m*m, 2*D*D)
    cdf = add(rat(ONE, 1, 2), rat(mul(PHI0, u), m, D))
    # Multiply the truncated moments by exp(x^2/4).
    w = inverse(e)
    phi = mul(PHI0, e)
    f0 = mul(w, cdf)
    f1 = add(rat(f0, m, D), phi)
    f2 = add(rat(f1, m, D), f0)
    return phi, w, f0, f1, f2


def hermite(phis, xs, last):
    # H_j(x) = phi(0) exp(-x^2/4) He_j(x)/sqrt(j!).
    # Output integers approximating B H_j for all knots simultaneously.
    old = [0]*len(xs)
    row = [1]*len(xs)
    scale = fac = 1
    for j in range(145):
        # Exact D^j He_j(x), followed by directed division.
        lo = isqrt(fac*Q*Q)
        cur = []
        for (a,b), z in zip(phis, row):
            u, v = a*z*B, b*z*B
            lb = min(u,v)//(scale*(lo if z<0 else lo+1))
            ub = up(max(u,v),scale*(lo+1 if z<0 else lo))
            check(ub-lb <= 2, 'initial interval')
            cur.append((lb+ub)//2)
        yield cur
        old, row = row, [x*y-j*D*D*z for x,y,z in zip(xs,row,old)]
        scale *= D
        fac *= j+1
        if j == 143:
            prev = cur

    # For j>=145 use the fixed point three-term recurrence. Rounding down
    # to the nearest integer and replacing sqrt(j) by a lower approximation
    # produce a local normalized error < 3/B, since |cur| <= 10 B and the
    # square roots have absolute error <= 1/B^2.
    scaled = [x*B*B for x in xs]
    root = isqrt(144*B**4)
    for j in range(145,last+1):
        last, root = root, isqrt(j*B**4)
        c, d = D*last, D*root
        prev, cur = cur, [(s*y-c*z)//d for s,y,z in zip(scaled, cur, prev)]
        yield cur


def decimal(t):
    return f'{t//B}.{t%B:028d}'


def profile(table):
    xs, ws = zip(*table)
    check(min(xs)>=0 and max(xs)<=12*D and 148<=M<=10**6, 'parameters')
    first = (0,0)
    phis = []
    for x, w in table:
        phi, _, f0, _, _ = scalar(-x)
        phis.append(phi)
        first = add(first, rat(f0,w,C))
    constant = first[0]*B//Q
    check(constant>0,'positive mean')

    # Hermite energy bound beyond M. The raw coefficient for n>M is at most
    # phi(0) ||a/C||_1 / [n^(1/4) sqrt(n-1/2-xmax^2/4)] in absolute value.
    n = M+1
    q = 4*D*D*n-2*D*D-max(xs)**2
    root = isqrt(isqrt(n*B**4))
    tail = up(PHI0[1]*sum(map(abs,ws))*B**3*2*D, C*Q*root*isqrt(q*B*B))
    summary={
        'minimum':str(F(min(xs),D)),
        'terms':len(xs),
        'mean_lower':decimal(constant),
        'normalized_tail_upper':decimal(up(tail*B,constant)),
    }

    # E_j=e_j^2+e_{j-1}^2-x e_j e_{j-1}/sqrt(j) for j>=144. This is
    # between 1/2 and 3/2 times the squared norm. Before rounding,
    # E_{j+1}=j E_j/(j+1)+e_j^2/(j+1) <= (1+1/(j+1)) E_j.
    # The local error increases the square root by at most 3/B,
    # giving |e_j| <= sqrt(2(j+1))*(4+3*j)/B < 10^10/B.
    error = 10**10*sum(map(abs,ws))

    def bounds():
        for n,row in enumerate(hermite(phis,xs,M-1), start=1):
            check(max(map(abs,row))<=10*B,'recurrence range')
            t = abs(sum(a*b for a,b in zip(ws,row)))
            raw = up((t+error)*B,C*isqrt(n*B*B))
            yield up(raw*B,constant)
        check(n==M,'last index')
        yield up(tail*B,constant)

    return summary,bounds()


def verify():
    left,u = profile(FIRST)
    right,v = profile(SECOND)
    check(0<P<1,'positive weights')
    value=P*F(left['minimum'])+(1-P)*F(right['minimum'])
    check(value>=F("1.2861"),'threshold')
    peak=0
    for n,(a,b) in enumerate(zip(u,v),start=1):
        sq=up(P.numerator*a*a+(P.denominator-P.numerator)*b*b,P.denominator)
        if n<=M and sq>peak:
            peak=sq
            arg=n
    check(n==M+1,'tail inclusion')
    bound=max(peak,sq)
    check(bound<B*B,('strict norm gap',bound))
    return {
        'status':'pass',
        'weights':[str(P),str(1-P)],
        'profiles':[left,right],
        'last_explicit_index':M,
        'largest_finite_bound_index':arg,
        'finite_column_norm_upper':decimal(isqrt(peak)+1),
        'tail_column_norm_upper':decimal(isqrt(sq)+1),
        'squared_norm_upper':decimal(up(bound,B)),
        'gap_lower':decimal(B-isqrt(bound)-1),
        'weighted_threshold':str(value)
    }


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2,sort_keys=True))
