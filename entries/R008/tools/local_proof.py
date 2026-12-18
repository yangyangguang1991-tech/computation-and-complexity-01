"""Verify the two different ranks of a CNOT over the binary field."""
from itertools import permutations


if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def rank(rows):
    basis = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return len(basis)


for n in range(2, 8):
    identity = [1 << i for i in range(2 * n)]
    for control, target in permutations(range(n), 2):
        # Coordinate order X0,Z0,X1,Z1,...
        gate = identity.copy()
        gate[2 * target] ^= identity[2 * control]
        gate[2 * control + 1] ^= identity[2 * target + 1]
        assert rank([x ^ y for x, y in zip(gate, identity)]) == 2
        for cut in range(1, 2 ** n - 1):
            side = sum(3 << (2 * v) for v in range(n) if cut >> v & 1)
            off = [row & ~side for i, row in enumerate(gate) if side >> i & 1]
            assert rank(off) == (((cut >> control) ^ (cut >> target)) & 1)
print('Both orientations of every cut through seven qubits.')
