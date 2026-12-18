"""Independent certificate check using row hitting sets and simultaneous closure. Python 3.10+."""
from hashlib import md5
from itertools import combinations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
FULL = (1 << 13) - 1


def input_arrays(k, checksum):
    raw = (HERE/f'critical_ca_13_2_{k}_3.txt').read_bytes()
    assert md5(raw).hexdigest() == checksum
    for line in raw.decode('ascii').splitlines():
        yield tuple(tuple(sum(1 << r for r, v in enumerate(w) if v == axis)
                          for axis in '012') for w in zip(*line.split()))


def completion_count(columns):
    # Build candidate blocks as transversals of every input partition.
    blocks = {s for s in range(1,FULL) if 3 <= s.bit_count() <= 7
              and all(all(s & t for t in column) for column in columns)}
    total = 0
    for a in blocks:
        if a.bit_count() > 4:
            continue
        rest = FULL ^ a
        b = rest
        while b:
            c = rest ^ b
            if b in blocks and c in blocks and (a.bit_count(),a)<(b.bit_count(),b)<(c.bit_count(),c):
                total += 1
            b = (b-1) & rest
    return total


def closure_check(n):
    full = (1 << n)-1
    windows = [sum(1 << ((i+d) % n) for d in range(7)) for i in range(n)]
    neighbours = [sum(1 << j for j in range(n) if 0 < min((j-i)%n,(i-j)%n) <= 6)
                  for i in range(n)]
    def rotations(bits):
        reverse = sum(1 << (n-1-i) for i in range(n) if bits >> i & 1)
        for base in (bits,reverse):
            for i in range(n):
                yield ((base << i) | (base >> (n-i))) & full
    def ruled_out(mask, r):
        for window in windows:
            known = window & mask
            if known.bit_count()+r < 8:
                continue
            while known.bit_count()+r <= 9:
                eligible = sum(1 << i for i in range(n) if mask >> i & 1 and
                               (known & neighbours[i]).bit_count()+r >= 7)
                extended = known | eligible
                if extended == known:
                    break
                known = extended
            if known.bit_count()+r > 9:
                return True
        return False
    seen = bytearray(1 << n)
    representatives = 0
    labelled = 0
    for h in range(1, full+1):
        size = h.bit_count()
        if size % 2 or size > 14 or seen[h]:
            continue
        orbit = set(rotations(h))
        for v in orbit:
            seen[v] = 1
        assert ruled_out(full ^ h, size//2), (n,h)
        representatives += 1
        labelled += len(orbit)
    return dict(n=n,representatives=representatives,labelled=labelled)


def main():
    a8 = list(input_arrays(8,'ef6227094239ae287e8c35a35255b3c4'))
    a9 = list(input_arrays(9,'39c9a4bfdcabe58f7ad287b05876fb09'))
    assert len(a8)==5 and len(a9)==4
    assert all(completion_count(a)==1 for a in a8)
    assert all(completion_count(s)==2 for a in a9 for s in combinations(a,7))
    print(json.dumps(dict(eight_bases=len(a8),nine_seven_faces=len(a9)*36,
                          cycles=[closure_check(19),closure_check(20)]),indent=2))


if __name__ == '__main__':
    main()
