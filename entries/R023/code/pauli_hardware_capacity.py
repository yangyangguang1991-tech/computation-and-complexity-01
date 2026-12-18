"""Exact setting capacity of the complete X, Z, XX, XZ, ZX Pauli list.

capacity --settings K --edges M       maximum sites with at most M matching edges
edges    --settings K --sites N       minimum matching size, or null if impossible
settings --sites N --edges M          minimum number of measurement settings
plan     --settings K --sites N       rows of a minimum-matching realization

The plan uses canonical physical pairs (0,1), (2,3), ... . These pairs can be
mapped to any hardware matching of the indicated size.
"""
from argparse import ArgumentParser
from itertools import islice
import json
from math import comb


def product_capacity(settings):
    if settings < 2:
        return 0
    return comb(settings, settings//2 + 1)


def ballot_count(positions, ones):
    """Paths starting at positions+1-2*ones, staying positive, ending at 1."""
    if positions < 2*ones:
        return 0
    if ones == 0:
        return 1
    return comb(positions, ones) - comb(positions, ones-1)


def prefix_gains(rank, budget):
    """Count positive ballot paths among the first budget colex rank-sets."""
    positions, ones = 2*rank+1, rank
    remaining = min(budget, comb(positions, ones))
    gains = 0
    while remaining and positions >= 2*ones:
        if remaining == comb(positions, ones):
            return gains + ballot_count(positions, ones)
        zero_block = comb(positions-1, ones)
        if remaining > zero_block:
            gains += ballot_count(positions-1, ones)
            remaining -= zero_block
            ones -= 1
        positions -= 1
    return gains


def budget_for_gain(rank, gain):
    """One-based unranking among positive paths, returning the colex rank."""
    if not gain:
        return 0
    positions, ones = 2*rank+1, rank
    if not 1 <= gain <= ballot_count(positions, ones):
        raise ValueError('Requested gain exceeds this setting count')
    skipped = 0
    while ones:
        good_zeros = ballot_count(positions-1, ones)
        if gain > good_zeros:
            gain -= good_zeros
            skipped += comb(positions-1, ones)
            ones -= 1
        positions -= 1
    return skipped+1


def capacity(settings, edges):
    if min(settings, edges) < 0:
        raise ValueError('Counts must be nonnegative')
    ordinary = product_capacity(settings)
    if settings < 4 or settings % 2 or edges == 0:
        return ordinary
    return ordinary + prefix_gains(settings//2-1, edges)


def minimum_edges(settings, sites):
    if min(settings, sites) < 0:
        raise ValueError('Counts must be nonnegative')
    gap = sites-product_capacity(settings)
    if gap <= 0:
        return 0
    if settings < 4 or settings % 2 or sites > comb(settings, settings//2):
        return None
    return budget_for_gain(settings//2-1,gap)


def minimum_settings(sites, edges):
    if min(sites, edges) < 0:
        raise ValueError('Counts must be nonnegative')
    if sites == 0:
        return 0
    low, high = 0, 2
    while capacity(high, edges) < sites:
        low, high = high, 2*high
    while high-low > 1:
        middle = (high+low)//2
        if capacity(middle, edges) >= sites:
            high = middle
        else:
            low = middle
    return high


def colex_masks(width, size):
    if size < 0 or size > width:
        return
    if size == 0:
        yield 0
        return
    mask = (1<<size)-1
    while mask < (1<<width):
        yield mask
        least = mask & -mask
        raised = mask+least
        mask = raised | (((mask ^ raised)//least) >> 2)


def plan(settings, sites):
    pairs = minimum_edges(settings, sites)
    if pairs is None:
        raise ValueError('No plan covers this many sites in the specified settings')
    if sites == 0:
        return [[] for _ in range(settings)]
    if settings == 2:
        return [['X'],['Z']]
    rank = settings//2-1
    regular = (1<<(settings-1))-1
    full = (1<<settings)-1
    lows = [regular ^ g for g in islice(colex_masks(settings-1,rank),pairs)]
    forbidden = set()
    for low in lows:
        missing = full ^ low
        while missing:
            bit = missing & -missing
            forbidden.add(low|bit)
            missing ^= bit
    high = (s for s in colex_masks(settings,settings//2+1) if s not in forbidden)
    labels = [low for low in lows for _ in range(2)]
    labels.extend(islice(high,sites-2*pairs))
    assert len(labels) == sites
    return [[i^1 if c==settings-1 and i<2*pairs else ('X' if x & (1<<c) else 'Z')
             for i,x in enumerate(labels)] for c in range(settings)]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command',required=True)
    fields = {'capacity':('settings','edges'),'edges':('settings','sites'),
              'settings':('sites','edges'),'plan':('settings','sites')}
    for name, args in fields.items():
        sub = commands.add_parser(name)
        for arg in args:
            sub.add_argument('--'+arg,required=True,type=int)
    args = parser.parse_args()
    values = [getattr(args, name) for name in fields[args.command]]
    functions = {'capacity':capacity,'edges':minimum_edges,'settings':minimum_settings,'plan':plan}
    try:
        result = functions[args.command](*values)
    except ValueError as error:
        parser.error(str(error))
    key = {'capacity':'maximumSites','edges':'minimumMatching','settings':'minimumSettings',
           'plan':'settings'}[args.command]
    print(json.dumps({key:result},indent=2))
