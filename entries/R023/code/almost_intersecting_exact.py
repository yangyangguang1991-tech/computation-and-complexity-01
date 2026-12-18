"""Exact maximum size of a uniform family with a specified disjoint matching.

Run `python almost_intersecting_exact.py size 9 4 2` for a cardinality, or
replace `size` with `family` for the explicit list (elements numbered from 1).
The `nonintersecting` command takes only n and d and requires at least one pair.
"""

import argparse
import json
from itertools import islice
from math import comb

from pauli_hardware_capacity import colex_masks


def pair_limit(n, d):
    if n < 0 or d < 1:
        raise ValueError('The ground size must be nonnegative and the uniformity positive')
    return comb(2*d-1, d) if n >= 2*d else 0


def binomial_expansion(value, rank, largest):
    """Yield (a, j) of the greedy expansion, with strictly decreasing a and j."""
    for j in range(rank, 0, -1):
        if value == 0:
            return
        while comb(largest, j) > value:
            largest -= 1
        yield largest, j
        value -= comb(largest, j)
        largest -= 1


def maximum_size(n, d, pairs):
    limit = pair_limit(n, d)
    if not 0 <= pairs <= limit:
        return None
    if n < 2*d:
        return comb(n, d)
    extra = n-2*d
    basis = binomial_expansion(limit-pairs, d, 2*d-1)
    return 2*pairs + sum(comb(extra+a, a-j) for a, j in basis)


def maximum_nonintersecting(n, d):
    limit = pair_limit(n, d)
    if limit == 0:
        return None
    one = comb(n-1, d-1) - comb(n-d-1, d-1) + 2
    return max(one, 2*limit)


def extremizer_masks(n, d, pairs):
    limit = pair_limit(n, d)
    if not 0 <= pairs <= limit:
        raise ValueError('The specified number of disjoint pairs is infeasible')
    if n < 2*d:
        yield from colex_masks(n, d)
        return
    core = (1 << (2*d-1))-1
    center = 1 << (2*d-1)
    exceptions = []
    for small in islice(colex_masks(2*d-1, d-1), pairs):
        exceptional = core ^ small
        exceptions.append(exceptional)
        yield exceptional
        yield center | small
    if pairs == limit:
        return
    for tail in colex_masks(n-1, d-1):
        # Coordinates after the center move one bit up when the center is inserted.
        inner = tail & core
        if all(inner & exceptional for exceptional in exceptions):
            yield center | inner | ((tail ^ inner) << 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    for name in ('size', 'family', 'nonintersecting'):
        command = commands.add_parser(name)
        command.add_argument('n', type=int)
        command.add_argument('d', type=int)
        if name != 'nonintersecting':
            command.add_argument('pairs', type=int)
    args = parser.parse_args()
    try:
        if args.action == 'nonintersecting':
            result = {'maximumSize': maximum_nonintersecting(args.n, args.d)}
        else:
            size = maximum_size(args.n, args.d, args.pairs)
            result = {'maximumSize': size}
            if size is not None and args.action == 'family':
                result['members'] = [[i+1 for i in range(args.n) if mask >> i & 1]
                                     for mask in extremizer_masks(args.n, args.d, args.pairs)]
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, ensure_ascii=False))


if __name__ == '__main__':
    main()
