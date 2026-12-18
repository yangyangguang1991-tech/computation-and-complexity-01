"""Compute the maximal time prefix forced by single-site prime-digit implications."""
from math import gcd, prod
from pathlib import Path
import json
import sys

from period_divisors import Certificate, factors


def universal_status(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive horizon required")
    powers = factors(n)
    repeated = [s for s, a in powers.items() if a >= 2]
    if len(repeated) >= 3:
        return "counterexample exists"
    if len(powers) <= 3:
        return "all schedules decode"
    return "outside classification"


def attainable_moduli(n):
    """Classification is over all alphabets with product n, and all certified schedules."""
    if universal_status(n) == "all schedules decode":
        return [n]
    powers = factors(n)
    if len(powers) != 3:
        raise ValueError("exact list requires at most three distinct primes")
    from period_divisors import divisors
    return divisors(n // prod(powers)**2) + [n]


def query(cert, phases, settings):
    if cert.reason:
        raise ValueError(cert.reason)
    if len(phases) != len(cert.words) or any(type(t) is not int for t in phases):
        raise ValueError("one integer phase per site required")
    if (len(settings) != len(cert.words) or
            any(type(y) is not int or not 0 <= y < q for y,q in zip(settings,cert.alphabets))):
        raise ValueError("one valid symbol per site required")
    residue, modulus = 0, 1
    steps = []
    while modulus < cert.deadline:
        options = []
        move = None
        for i, (offset,y) in enumerate(zip(phases,settings)):
            for p in cert.primes:
                child = modulus*p
                if cert.deadline % child:
                    continue
                d = gcd(child,cert.sizes[i])
                table = cert.tables[i][d]
                hits = [h for h in range(p) if ((residue+offset+modulus*h)%d,y) in table]
                if len(hits) == 1:
                    move = {"modulus":modulus,"site":i,"prime":p,"digit":hits[0]}
                    break
                if not hits:
                    raise ArithmeticError("target disappeared despite tight coverage")
                options.append({"site":i,"prime":p,"two_digits":hits[:2]})
            if move:
                break
        if move is None:
            return {"status":"stalled","modulus":modulus,"residue":residue,
                    "remaining":cert.deadline//modulus,"trace":steps,"obstruction":options}
        steps.append(move)
        residue += move["digit"]*modulus
        modulus *= move["prime"]
    return {"status":"decoded","residue":residue,"modulus":modulus,"remaining":1,"trace":steps}


def run(data):
    cert = Certificate(data["alphabets"], data["words"])
    if cert.reason:
        return cert.describe()
    result = {"feasible":True,"horizon":cert.deadline,"periods":cert.sizes,
              "universal_status":universal_status(cert.deadline)}
    if len(cert.primes) <= 3:
        result["possible_terminal_moduli_over_all_schedules"] = attainable_moduli(cert.deadline)
    if "settings" in data:
        result["query"] = query(cert, data["phases"], data["settings"])
    return result


def prepend(data, d):
    """Add a first residue to site zero. Use the supplied clocks once per block of d times."""
    if type(d) is not int or d < 1 or not data["words"]:
        raise ValueError("a positive prefix and at least one word are required")
    words = []
    for i, word in enumerate(data["words"]):
        if i == 0:
            words.append([d*y+h for y in word for h in range(d)])
        else:
            words.append([y for y in word for _ in range(d)])
    alphabets = list(data["alphabets"])
    alphabets[0] *= d
    return {"words":words,"alphabets":alphabets}


def example():
    from decoder_obstruction import generate
    from decoder_samples import cascade, delayed
    bad = generate(2,3,5)
    later = delayed()
    return {"three_primes":run(cascade()), "at_root":run(bad), "after_prefix":run(later)}


if __name__ == "__main__":
    if len(sys.argv) == 1:
        output = example()
    elif len(sys.argv) == 2:
        output = run(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8-sig")))
    else:
        raise SystemExit("supply one JSON schedule")
    print(json.dumps(output, sort_keys=True, indent=2))
