"""Exact regression tests for the two scales of R092.

Run python simulation_check.py.  The output JSON is saved beside the script.
All probability calculations use fractions.Fraction.  The geometric sampler
is enumerated with the actual private input at each local split.  Thus the
tests of conditional likelihoods do not assume the closed forms they check.

Two negative controls reverse the fallback labels and omit the simulator's
change of branch weights.  These checks do not replace the analytic bounds.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, prod
from pathlib import Path
import json


SIGNS = (-1, 1)
INPUTS = tuple(product(SIGNS, repeat=2))
ZERO, ONE = F(0), F(1)
MODELS = ("agreement", "disagreement", "reversed")


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def ideal(a, s, t):
    return {("H", s): (1 + a*s*t)/2, ("V", t): (1 - a*s*t)/2}


def ref_mean(a, z):
    kind, sign = z
    return (sign, a*sign) if kind == "H" else (-a*sign, sign)


def tv(p, q):
    return sum((abs(p.get(i, ZERO) - q.get(i, ZERO))
                for i in p.keys() | q.keys()), ZERO)/2


def split(a, pair, depth, state):
    # state gives posterior means *before* sending, not the actual inputs.
    speaker = depth % 2
    old = state[speaker]
    if depth == 0:
        children = (-a, a)
    elif depth == 1:
        sign = 1 if state[0] > 0 else -1
        children = (F(-sign), sign*a)
    else:
        sign = 1 if old > 0 else -1
        children = (F(sign), -sign*a)
    weight = (old-children[1])/(children[0]-children[1])
    ans = []
    for bit, (new, mass) in enumerate(zip(children, (weight, 1-weight))):
        prob = mass * (1+pair[speaker]*new)/(1+pair[speaker]*old)
        label = (("H", "V")[speaker], int(new)) if abs(new) == 1 else None
        child = (new, state[1]) if speaker == 0 else (state[0], new)
        ans.append((bit, prob, child, label))
    require(sum(x[1] for x in ans) == 1 and min(x[1] for x in ans) >= 0,
            "conditional sender probabilities")
    return ans


def continuation(a, pair, depth, state):
    """Enumerate one full cycle after initialization and sum repetitions."""
    masses = defaultdict(F)
    if depth < 2:
        for bit, p, newstate, z in split(a, pair, depth, state):
            if not p:
                continue
            if z is not None:
                masses[z] += p
            else:
                for label, weight in continuation(a, pair, depth+1, newstate).items():
                    masses[label] += p*weight
    else:
        start, surviving = state, ONE
        for j in range(depth, depth+4):
            yes, no = split(a, pair, j, state)
            require(yes[3] is not None and no[3] is None, "cycle structure")
            if yes[1]:
                masses[yes[3]] += surviving*yes[1]
            surviving *= no[1]
            state = no[2]
        require(state == start, "return to original inner corner")
        require(surviving == ((1-a)/(1+a))**4, "pointwise four-step cycle")
        masses = {z: p/(1-surviving) for z, p in masses.items()}
    require(sum(masses.values()) == 1, "conditional continuation normalized")
    return masses


def actual(a, pair, n, mode):
    active = [((), (ZERO, ZERO), ONE)]
    law = defaultdict(F)
    for depth in range(n):
        following = []
        for history, state, mass in active:
            for bit, prob, child, z in split(a, pair, depth, state):
                if not prob:
                    continue
                path = history + (bit,)
                if z is not None:
                    law[("hit", path), z, z] += mass*prob
                else:
                    following.append((path, child, mass*prob))
        active = following
    s, t = pair
    for history, state, mass in active:
        if mode == "agreement":
            for label, weight in continuation(a, pair, n, state).items():
                record = ("rescue", history, pair[n % 2], label)
                law[record, label, label] += mass*weight
        else:
            record = ("reveal", history, pair[n % 2], pair[1 - n % 2])
            u, v = ("H", s), ("V", t)
            if mode == "reversed":
                u, v = v, u
            law[record, u, v] += mass
    require(sum(law.values()) == 1, "actual law normalized")
    return dict(law)


def simulators(real):
    """One common row per local input and honest label under the fair prior."""
    rows = defaultdict(lambda: defaultdict(F))
    for pair, P in real.items():
        for observation, p in P.items():
            record, u, v = observation
            for side in (0, 1):
                honest = (v, u)[side]
                rows[side, pair[side], honest][observation] += p/4
    for row in rows.values():
        total = sum(row.values())
        for obs in row:
            row[obs] /= total
    return rows


def simulated(a, pair, side, rows):
    law = defaultdict(F)
    for z, mass in ideal(a, *pair).items():
        row = rows.get((side, pair[side], z))
        if row is None:
            # A zero conditioning row may still receive positive ideal mass.
            row = {(("unused",), z, z): ONE}
        for observation, q in row.items():
            law[observation] += mass*q
    require(sum(law.values()) == 1, "ideal joint law normalized")
    return dict(law)


def check_common(a, pair, P, QA, QB, stats):
    """Check event directions in the three-law minimum, before applying KL."""
    eta = (1-a)/2
    p3 = p_equal = ZERO
    for obs, p in P.items():
        mass = min(p, QA.get(obs, ZERO), QB.get(obs, ZERO))
        if not mass:
            continue
        p3 += mass
        _, u, v = obs
        if u == v:
            p_equal += mass
        ux, uy = ref_mean(a, u)
        vx, vy = ref_mean(a, v)
        s, t = pair
        require(ideal(a, s, t).get(u, ZERO) and ideal(a, s, t).get(v, ZERO),
                "both labels compatible on common support")
        plus = u[0] == "H" and v[0] == "V"
        minus = u[0] == "V" and v[0] == "H"
        require((u == v) or plus or minus, "no different same-orientation labels")
        require(int(plus)-int(minus) == int(u[0] == "H")-int(v[0] == "H"),
                "orientation count identity")
        if minus:
            stats["minus_support_atoms"] += 1
            require(vx == s and (1+s*ux)/2 <= 1-eta, "minus event marginal cost")
        if plus:
            stats["plus_support_atoms"] += 1
        ratio = F(1+t*vy, 1+t*uy)
        require(0 < ratio <= (1/eta if plus else 1), "log-ratio sign and upper bound")
    mismatch = sum(p for (_, u, v), p in P.items() if u != v)
    require(p3 >= 1-tv(P, QA)-tv(P, QB), "three-law intersection lower bound")
    require(p_equal >= p3-mismatch, "agreement-restricted intersection")
    if p_equal < p3:
        stats["agreement_restriction_strict"] += 1


def check_one(a, n, mode, stats):
    m, q, eta = n+2, (1-a)/(1+a), (1-a)/2
    D = 4*q**(-4)/(1+a)
    B = 2*D/eta
    delta = D*q**m
    real = {pair: actual(a, pair, n, mode) for pair in INPUTS}
    rows = simulators(real)
    if n == 1:
        rH = rV = ONE
    else:
        tail, e = q**(n-2)/(1+a), (-1)**n
        rH, rV = tail*(1+e*a), tail*(1-e*a)
    data = {}
    for pair, P in real.items():
        stats["fixed_input_laws"] += 1
        s, t = pair
        target = ideal(a, *pair)
        h, g = target["H", s], target["V", t]
        failure = sum(p for (r, _, _), p in P.items() if r[0] != "hit")
        require(failure == h*rH+g*rV <= delta, "pointwise residual formula")
        if n >= 2:
            require(failure == tail*(1+e*a*a*s*t), "conditional tail by parity")
        hit = defaultdict(F)
        outputs = defaultdict(F)
        for (r, u, v), p in P.items():
            outputs[u, v] += p
            if r[0] == "hit":
                hit[u] += p
        require(hit["H", s] == h*(1-rH) and hit["V", t] == g*(1-rV),
                "completed label probabilities on each input")
        plain = tv(outputs, {(z, z): p for z, p in target.items()})
        require(plain == (0 if mode == "agreement" else failure), "uncorrupted TV")
        Qs = [simulated(a, pair, side, rows) for side in (0, 1)]
        check_common(a, pair, P, *Qs, stats)
        distributions = []
        for side, Q in enumerate(Qs):
            require(set(P) <= set(Q), "pointwise absolute continuity")
            law = defaultdict(F)
            chi = ZERO
            for obs, mass in Q.items():
                z = P.get(obs, ZERO)/mass
                chi += mass*(z-1)**2
                record, u, v = obs
                if obs in P:
                    law[z] += P[obs]
                if mode == "agreement":
                    if record[0] == "hit":
                        require(z == 1, "exact success likelihood")
                    require(z <= 1/eta, "agreement fallback ratio")
                else:
                    expected = ((1-rH if v[0] == "H" else 1+rH*h/g) if side == 0
                                else (1-rV if u[0] == "V" else 1+rV*g/h))
                    if mode == "reversed":
                        if z != expected:
                            stats["reversed_label_violations"] += 1
                    else:
                        require(z == expected, "disagreement likelihood on all ideal atoms")
                        require(abs(z-1) <= B*q**m and abs(z-1) <= q**(m-5),
                                "pointwise likelihood bounds")
                        if not z:
                            stats["ideal_only_atoms"] += 1
            moment = sum(r*p for r, p in law.items())
            require(moment == 1+chi, "second moment under the two measures")
            if mode == "agreement":
                require(moment <= 1+delta/eta, "agreement moment bound")
            if mode == "disagreement":
                require(chi == (rH*rH*h/g if side == 0 else rV*rV*g/h),
                        "exact disagreement chi square")
                require(chi <= B*B*q**(2*m) and chi <= q**(2*m-9),
                        "quadratic moment bound")
            distributions.append(dict(law))
        data[pair] = (distributions, plain)
    return data


def multiply(laws):
    ans = {ONE: ONE}
    for law in laws:
        expanded = defaultdict(F)
        for x, p in ans.items():
            for y, s in law.items():
                expanded[x*y] += p*s
        ans = dict(expanded)
    return ans


def mix_error(law, w, tuned=True):
    """One exactly simulated one-way branch, one absent branch, one product."""
    ideal_weight = (1+w)/2 if tuned else w
    product_overlap = sum(p*min(w, ideal_weight/z) for z, p in law.items())
    return 1-(1-w)/2-product_overlap


def check_mixtures(a, n, mode, data, stats):
    q, eta, m = (1-a)/(1+a), (1-a)/2, n+2
    D = 4*q**(-4)/(1+a)
    B = 2*D/eta
    x = D*q**m/eta if mode == "agreement" else B*B*q**(2*m)
    for k in (1, 2, 3):
        w = ONE/(8*(1+x)**k)  # >= exp(-kx)/8, fully rational witness
        for pairs in product(INPUTS, repeat=k):
            stats["product_input_vectors"] += 1
            plain = 1-prod(1-data[pair][1] for pair in pairs)
            require(w*plain <= F(1, 2)-w/4, "uncorrupted scaled mixture")
            for side in (0, 1):
                law = multiply([data[pair][0][side] for pair in pairs])
                require(sum(law.values()) == 1, "product law normalized")
                require(sum(z*p for z, p in law.items()) <= (1+x)**k,
                        "product moment bound")
                threshold = (1+w)/(2*w)
                bad = sum(p for z, p in law.items() if z > threshold)
                require(bad <= F(1, 4), "Markov uncovered mass")
                require(mix_error(law, w) <= F(1, 2)-w/4, "half gap")
                if mode == "disagreement":
                    bad2 = sum((p for z, p in law.items() if z > 2), ZERO)
                    tuned = mix_error(law, F(1, 3))
                    require(tuned <= (1+bad2)/3, "one-third mixture threshold")
                    naive = mix_error(law, F(1, 3), tuned=False)
                    require(tuned <= naive, "rescaling the product simulator helps")
                    if naive > tuned:
                        stats["strict_simulator_weight_improvements"] += 1


def large_binomial_check(stats):
    """Nonempty likelihood tail inside the small-v Hoeffding regime."""
    n, k, a = 12, 384, F(1, 3)
    q, m, eta = (1-a)/(1+a), n+2, (1-a)/2
    B = 8*q**(-4)/((1+a)*eta)
    v = k*q**(2*m)
    law = check_one(a, n, "disagreement", stats)[(1, 1)][0][0]
    (lo, p), (hi, r) = sorted(law.items())
    require(B*B*v <= F(1, 3), "B^2 v <= 1/3 < (log 2)/2")
    tail = sum(comb(k, j)*p**(k-j)*r**j for j in range(k+1)
               if lo**(k-j)*hi**j > 2)
    # log 2 < 1 implies the dyadic bound below is no larger than the
    # exponential bound in the note, with no floating point comparison.
    dyadic = F(1, 2)**ceil(ONE/(8*B*B*v))
    require(0 < tail <= dyadic, "nonempty Hoeffding tail upper check")
    power = 0
    while tail <= F(1, 2)**(power+1):
        power += 1
    return {"a": str(a), "k": k, "m": m, "input_pair_repeated": [1, 1],
            "side": "Alice", "B_squared_v": str(B*B*v),
            "tail_positive": True, "upper_comparison": str(dyadic),
            "tail_between": f"(2^-{power+1}, 2^-{power}]"}


def main():
    stats = Counter()
    parameters = [F(1, 7), F(1, 3), F(3, 5), F(4, 5)]
    for a in parameters:
        for n in range(1, 10):
            for mode in MODELS:
                data = check_one(a, n, mode, stats)
                if mode != "reversed":
                    check_mixtures(a, n, mode, data, stats)
    special = large_binomial_check(stats)
    for field in ("plus_support_atoms", "minus_support_atoms", "ideal_only_atoms",
                  "reversed_label_violations", "agreement_restriction_strict",
                  "strict_simulator_weight_improvements"):
        require(stats[field] > 0, field)
    output = {"passed": True, "arithmetic": "exact fractions.Fraction",
              "biases": [str(a) for a in parameters], "m_range": [3, 11],
              "product_k": [1, 2, 3],
              "models": ["agreement", "disagreement", "reversed negative control"],
              "all_fixed_inputs_enumerated": True,
              "rational_mixing_weight": "1/(8*(1+x)^k)",
              "checks": dict(stats), "additional_binomial_example": special}
    text = json.dumps(output, indent=2, ensure_ascii=False) + "\n"
    Path(__file__).with_suffix(".json").write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
