"""Verify upper and lower certificates for the Gaussian exchange threshold.

Standard library only. Run python -I -B optics_analytic_dual.py.
A knot (m,a) denotes (a/C)*exp(x^2/4)*(x-t)_+^2 as a function of t,
for KNOTS, and (a/C)*exp(x^2/4)*1_{t>=x} for STEPS, where x=m/D. Only integers and directed rational bounds enter this check.
The candidate was found with floating point linear programming.
"""
from fractions import Fraction as F
from math import isqrt
import json

D, C = 1000, 10**10
N = 130000
M = 430000
STEPS = [
    (1278, 51280530679591),
    (1282, -80725890006363),
    (1286, 24170842277256),
    (1290, 3595404493878),
    (1298, 103434625573),
    (1302, 976486744691),
    (1314, 103671793364),
    (1318, 149148962687),
    (1328, 113131165641),
    (1338, 52555151503),
    (1348, 38124255537),
    (1358, 23418957799),
    (1368, 21227085386),
    (1378, 17781599668),
    (1388, 13724415260),
    (1398, 8646746879),
    (1408, 6548855749),
    (1418, 4548917711),
    (1428, 7080186892),
    (1448, 2714453016),
    (1458, 4387329525),
    (1468, 8106226376),
    (1478, -1242992297),
    (1488, 5148377539),
    (1498, 2541897359),
    (1508, 3132119170),
    (1518, 5216870926),
    (1528, -3463704045),
    (1538, -557322399),
    (1548, 1222459705),
    (1558, 5721213550),
    (1568, -2506227193),
    (1578, 3053069649),
    (1613, 4442503835),
    (1648, -1753622177),
    (1683, -273163224),
    (1718, 3009435837),
    (1753, -669839574),
    (1788, 2028312845),
    (1823, -98075025),
    (1858, 1409729832),
    (1893, 1110166960),
    (1928, -1158174799),
    (1963, 339375645),
    (1998, -344303466),
    (2033, 982068854),
    (2068, 972011297),
    (2103, -909388596),
    (2138, 878791160),
    (2173, 106121738),
    (2208, 227495867),
    (2243, 134506100),
    (2278, -14404547),
    (2398, 632489334),
    (2518, -76830520),
    (2638, -3322042),
    (2758, 214518250),
    (2878, -17643136),
    (2998, 180258714),
    (3118, 214517989),
    (3238, 208534351),
    (3358, 131356863),
    (3478, -65910483),
    (3598, 62163423),
    (3718, -328122505),
    (3838, 93986038),
    (3958, -84924919),
    (4078, 521103560),
    (4198, 172351464),
    (4318, 329172200),
    (4438, 230320208),
    (4558, 416124853),
    (4678, 383557576),
    (4798, 606405036),
    (4918, 353560518),
    (5038, 556718003),
    (5112, 498637272),
    (5202, 993029683),
    (5292, 133947308),
    (5382, 1922061785),
    (5472, -128974860),
    (5562, 662576276),
    (5652, -430171649),
    (5742, 261318813),
    (5832, -1104486706),
    (5922, -744576426),
    (6012, -3578787472),
    (6102, -5982451761),
    (6192, -9039734015),
    (6282, -6244197124),
    (6310, -279396749),
    (6334, -10468153867),
    (6346, 17065465500),
    (6358, -19704081484),
    (6372, 32168419891),
    (6382, -121978995131),
    (6394, 858988773715),
    (6406, -1051046495462),
    (6418, 280299945117),
    (6430, 32817569750),
    (6442, -5803327794),
    (6454, 350170678),
    (6466, 8006458575),
    (6552, -1860834840),
    (6642, 1503111816),
    (6732, 1082501099),
    (6822, -573474135),
    (6912, -187616424),
    (7002, 86641233),
    (7092, -547956986),
    (7182, -1014480072),
    (7272, -93701339),
    (7362, -304645584),
    (7452, -386485531),
    (7542, -453823205),
    (7632, 1049383144),
    (7668, -1044266525),
    (7868, 260160757),
    (8068, 73499517),
    (8268, -294703614),
    (8468, -906060359),
    (8668, -391086442),
    (8868, 446099898),
    (9068, 944124270),
    (9268, 1762625180),
    (9468, 1531830716),
    (9668, 807558038),
    (9868, -323332319),
    (10068, -1103707648),
    (10268, -1473086946),
    (10468, -1501292708),
    (10668, 2030748330),
    (10868, 2553630375),
    (11068, -4470080117),
    (11268, 5812382014),
    (11468, -1725608611),
    (11668, 1847354283),
    (11868, 893333520)
]
KNOTS = [
    (1286, 96449113441),
    (1282, -53571970242),
    (1273, -12967982304),
    (1263, -8919574652),
    (1250, -4493471164),
    (1235, -4070134833),
    (1219, -3378226945),
    (1201, -840641499),
    (1182, -1712950696),
    (1162, -1413359721),
    (1140, -1273111194),
    (1117, -844565404),
    (1093, -786903957),
    (1068, -570983175),
    (1042, -652046910),
    (1015, -469512036),
    (988, -575326197),
    (959, -510909234),
    (929, -432588943),
    (899, -349831841),
    (867, -401432859),
    (835, -58151892),
    (802, -83458197),
    (768, -69404690),
    (733, -179975900),
    (698, -160284787),
    (662, -144817740),
    (625, -207343617),
    (587, -118148347),
    (549, -115929356),
    (389, -248749906),
    (348, -210177427),
    (305, -5404184),
    (219, -89301833),
    (175, -84151890),
    (130, -17938212),
    (39, -296634),
    (-55, 105609664),
    (-103, 50606423),
    (-151, 164533492),
    (-299, 37446315),
    (-350, 23038341),
    (-401, 46750384),
    (-504, 50283954),
    (-557, 73375731),
    (-610, 58107600),
    (-663, 177305890),
    (-718, 258914313),
    (-772, 183329939),
    (-827, 376189398),
    (-883, 293741877),
    (-939, 278549497),
    (-996, 55894920),
    (-1053, 93591321),
    (-1110, 91079273),
    (-1286, -52880031),
    (-1362, -78080650),
    (-1438, -267768514),
    (-1512, -116158091),
    (-1586, -462151662),
    (-1659, -482928783),
    (-1732, -282722014),
    (-1803, -252117384),
    (-1874, -152980147),
    (-1943, -112891681),
    (-2012, -147605552),
    (-2080, -92482762),
    (-2147, -201460086),
    (-2213, -224362065),
    (-2279, -188825093),
    (-2343, -316987398),
    (-2407, -309698191),
    (-2469, -254631422),
    (-2531, -226231706),
    (-2592, -166666470),
    (-2651, -177341606),
    (-2710, -114541245),
    (-2768, -218965420),
    (-2824, -210401425),
    (-2988, -506859927),
    (-3040, -107740199),
    (-3091, -13288788),
    (-3374, 210975473),
    (-3416, 543916447),
    (-3458, 474031813),
    (-3498, 567585792),
    (-3536, 640273020),
    (-3573, 530805027),
    (-3608, 661417451),
    (-3642, 748749615),
    (-3674, 1045327085),
    (-3704, 1069154946),
    (-3732, 950761209),
    (-3759, 488574703),
    (-3783, 2412794254),
    (-3839, -3088944357),
    (-3851, -21712435692),
    (-3865, 11580964924),
    (-3877, 1773333595),
    (-3893, 1416603122),
    (-3912, 147407843),
    (-3933, 589580290),
    (-3957, 273830210),
    (-3984, 33195777),
    (-4012, 90507003),
    (-4042, 24642706),
    (-4143, -9419809),
    (-4180, -169108622),
    (-4218, -28533946),
    (-4258, -169723379),
    (-4342, -15733938),
    (-4386, -15152342),
    (-4431, -10748400),
    (-4478, -118647553),
    (-4575, -66834512),
    (-4782, -13596968),
    (-4892, -26017411),
    (-4948, -6439613),
    (-5006, 7474630),
    (-5065, -14781537),
    (-5185, 41049964),
    (-5247, 98053484),
    (-5309, 84052998),
    (-5373, 172520390),
    (-5437, 51888735),
    (-5503, 152848475),
    (-5569, 165076309),
    (-5636, 106709942),
    (-5704, 76901084),
    (-5773, 6645675),
    (-6057, 5699561),
    (-6130, 49909763),
    (-6204, -4503327),
    (-6278, -16383725),
    (-6354, 20676316),
    (-6555, 117571059),
    (-6678, 352233448),
    (-6799, 228732549),
    (-6917, 247567793),
    (-7033, 123775687),
    (-7147, 127165789),
    (-7259, 164579709),
    (-7368, 122335369),
    (-7475, 158263786),
    (-7681, -93230483),
    (-7780, -193340399),
    (-7876, -210358184),
    (-7970, -345481346),
    (-8061, -85625312),
    (-8149, -212117852),
    (-8234, -51333637),
    (-8316, 76755170),
    (-8394, 301125661),
    (-8470, 135638067),
    (-8541, 123052809),
    (-8734, -496168431),
    (-8790, -556477937),
    (-8841, -236476163),
    (-8928, 1475791076),
    (-8962, 474639438),
    (-8988, -2014561158),
    (-9016, 546310058),
    (-9076, -45399891),
    (-9116, -69294572),
    (-9163, -36737720),
    (-9214, -133858470),
    (-9395, -82613225),
    (-9463, -61837467),
    (-9610, 25569983),
    (-9770, 41889665),
    (-9855, 22148629),
    (-9943, 39283232),
    (-10034, 24820960),
    (-10224, 43315852),
    (-10323, 12340055),
    (-10529, 79539681),
    (-10636, -32759233),
    (-10745, -2005629),
    (-10857, -59062579),
    (-10971, -9504607),
    (-11205, 23998640),
    (-11326, -26823848),
    (-11449, -59733386),
    (-11574, -166601233),
    (-11774, -190504519),
    (-11974, -741840)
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


def base():
    h0 = h1 = h2 = energy = acc = (0, 0)
    phis = []
    for x, a in KNOTS:  # decreasing x
        phi, w, f0, f1, f2 = scalar(x)
        phis.append(phi)
        h0 = add(h0, rat(f2, a, C))
        h1 = add(h1, rat(f1, -2*a, C))
        h2 = add(h2, rat(f0, a, C))
        # ||g''||^2 = 4 sum c_i c_j w_i w_j Phi(min(x_i,x_j)).
        w1 = rat(w, a, C)
        energy = add(energy, mul(rat(f0, 4*a, C), add(w1, rat(acc, 2))))
        acc = add(acc, w1)
    root2 = isqrt(2*Q*Q)
    return h0, h1, mul(h2, (root2, root2+1)), energy, phis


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


def upper():
    xs, ws = zip(*KNOTS)
    check(tuple(sorted(xs,reverse=True)) == xs and max(map(abs,xs)) <= 12*D, 'knots')
    check(148 <= N <= 10**6, 'recurrence range')
    h0, h1, h2, energy, phis = base()
    check(h0[0]>0 and energy[0]>0, 'positive constants')
    finite = sum(up(B*max(map(abs,h)), Q) for h in (h1,h2))
    lower = 0 if h2[0]<=0<=h2[1] else B*min(map(abs,h2))//Q
    spent = 2*lower**2

    # Error propagation for j>=144. At a knot x let e_j be the error.
    # E_j=e_j^2+e_{j-1}^2-x e_j e_{j-1}/sqrt(j) lies between 1/2
    # and 3/2 times the squared Euclidean norm. Before the local rounding,
    # E_{j+1}=j E_j/(j+1)+e_j^2/(j+1) <= (1+1/(j+1)) E_j.
    # The local error increases sqrt(E_{j+1}) by at most 3/B.
    # Thus |e_j| <= sqrt(2*(j+1))*(4+3*j)/B < 10^10/B.
    error = 10**10 * sum(map(abs,ws))
    for n, row in enumerate(hermite(phis, xs, N-3), start=3):
        check(max(map(abs,row)) <= 10*B, 'magnitude bound')
        # g_n = -2 sum c_i H_{n-3}(x_i)/sqrt(n(n-1)(n-2)).
        t = abs(sum(a*b for a,b in zip(ws,row)))
        root = isqrt(n*(n-1)*(n-2)*B*B)
        hi = up(2*(t+error)*B, C*root)
        lo = 2*max(0,t-error)*B//(C*(root+1))
        finite += hi
        spent += n*(n-1)*lo**2
    check(n==N, 'last index')
    # Bessel for g'' followed by sum_{n>N} 1/(n(n-1)) = 1/N.
    above = up(energy[1]*B*B, Q)
    check(above >= spent, 'Bessel bound')
    tail = isqrt(up(above-spent,N))+1
    first = B*h0[0]//Q
    gap = first-finite-tail
    check(gap>0, ('no strict gap',gap))
    return {
        'status': 'pass',
        'max_knot': str(F(max(xs),D)),
        'knots': len(xs),
        'last_index': N,
        'g0_lower': decimal(first),
        'finite_l1_upper_excluding_zero': decimal(finite),
        'tail_l1_upper': decimal(tail),
        'nonzero_l1_upper': decimal(finite+tail),
        'gap_lower': decimal(gap),
    }



def lower():
    xs, ws = zip(*STEPS)
    check(min(xs)>=0 and max(xs)<=12*D, 'step knots')
    check(148<=M<=10**6, 'step recurrence range')
    first = (0,0)
    phis = []
    for x, w in STEPS:
        phi, _, f0, _, _ = scalar(-x)
        phis.append(phi)
        first = add(first, rat(f0,w,C))
    constant = first[0]*B//Q
    # For n>=1, f_n = sum c_i H_{n-1}(x_i)/sqrt(n).
    error = 10**10 * sum(map(abs,ws))
    peak = 0
    for n, row in enumerate(hermite(phis, xs, M-1), start=1):
        check(max(map(abs,row)) <= 10*B, 'step magnitude bound')
        t = abs(sum(a*b for a,b in zip(ws,row)))
        peak = max(peak, up((t+error)*B, C*isqrt(n*B*B)))
    check(n==M, 'last step index')
    # From the Hermite energy estimate:
    # |f_n| <= phi(0) ||c||_1 / [n^(1/4) sqrt(n-1/2-xmax^2/4)].
    n = M+1
    q = 4*D*D*n-2*D*D-max(xs)**2
    root = isqrt(isqrt(n*B**4))
    tail = up(PHI0[1]*sum(map(abs,ws))*B**3*2*D, C*Q*root*isqrt(q*B*B))
    gap = constant-max(peak,tail)
    check(gap>0, ('no step gap',gap))
    return {
        'status':'pass',
        'min_knot': str(F(min(xs),D)),
        'steps': len(xs),
        'last_index': M,
        'f0_lower': decimal(constant),
        'finite_max_upper_excluding_zero': decimal(peak),
        'tail_sup_upper': decimal(tail),
        'gap_lower': decimal(gap),
    }


if __name__ == '__main__':
    print(json.dumps({'status':'pass','primal':lower(),'dual':upper()}, indent=2, sort_keys=True))
