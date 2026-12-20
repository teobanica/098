"""Minimum Walsh trades through (0,0) and the 21 wrong turns of order 8.

Run python3 trades.py (Python 3.10+). No input files or third-party modules.
Vectors are binary integers, with the low bit first. A board is a tuple of
row masks, with one bit per minus sign. XOR with a mask flips those sites.
"""
from itertools import combinations, permutations, product
from math import comb, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def dot(x, y):
    return (x & y).bit_count() % 2


def coordinates(x, basis):
    """The values of the basis vectors on x, packed into one integer."""
    return sum(dot(x, b) << i for i, b in enumerate(basis))


def span(basis):
    """The entry at index i is the linear combination specified by i."""
    vectors = [0]
    for b in basis:
        vectors += [x ^ b for x in vectors]
    return vectors


def spaces(k):
    """One basis of each subspace, always choosing the least new vector."""
    def extend(basis, vectors):
        yield basis
        for b in range(1, 1 << k):
            # In a greedy basis, b starts a new coset and is its minimum.
            if all((x ^ b) >= b for x in vectors) and (not basis or b > basis[-1]):
                yield from extend(basis + (b,), vectors + [x ^ b for x in vectors])
    yield from extend((), [0])


def gaussian(k, r):
    return prod(2**k - 2**i for i in range(r)) // prod(2**r - 2**i for i in range(r))


def maps(m):
    """Check the alternating-map construction against all permutations."""
    seed = [(0,), (0, 1), (0, 1, 3, 2), (0, 1, 3, 6, 7, 4, 5, 2)][m]
    pairs = list(combinations(range(m), 2))
    family = set()
    for bits in product(range(2), repeat=len(pairs)):
        rows = [0] * m
        for bit, (i, j) in zip(bits, pairs):
            rows[i] |= bit << j
            rows[j] |= bit << i
        family.add(tuple(y ^ coordinates(x, rows) for x, y in enumerate(seed)))
    n = 1 << m
    direct = set()
    for tail in permutations(range(1, n)):
        q = (0,) + tail
        if all(dot(x ^ y, q[x] ^ q[y]) for x, y in combinations(range(n), 2)):
            direct.add(q)
    assert direct == family and len(family) == 2**comb(m, 2)
    return family


def walsh(n):
    return tuple(sum(dot(i, j) << j for j in range(n)) for i in range(n))


def orthogonal(board):
    return all((a ^ b).bit_count() == len(board) // 2 for a, b in combinations(board, 2))


def trades(k, families):
    n = 1 << k
    h = walsh(n)
    seen = set()
    counts = [0] * (k + 1)
    for R in spaces(k):
        r = len(R)
        rows = span(R)
        # Each coset of the annihilator of R is a set of columns.
        cosets = [0] * (1 << r)
        for j in range(n):
            cosets[coordinates(j, R)] |= 1 << j
        for U in spaces(r):
            m = len(U)
            if m > 3:
                continue
            labels = span(U)
            for q in families[m]:
                flips = [0] * n
                for x, row in enumerate(rows):
                    label = labels[q[coordinates(x, U)]]
                    flips[row] = cosets[label]
                assert flips[0] & 1 and sum(a.bit_count() for a in flips) == n
                assert orthogonal(tuple(a ^ b for a, b in zip(h, flips)))
                assert tuple(flips) not in seen
                seen.add(tuple(flips))
                counts[r] += 1
    for r, count in enumerate(counts):
        expected = gaussian(k, r) * sum(gaussian(r, m) * 2**comb(m, 2)
                                        for m in range(min(r, 3) + 1))
        assert count == expected
    print(f"Order {n}: {sum(counts)} trades through (0,0), by dim R: {counts}")
    return seen


def crosses(trade_masks):
    """Find a repair for each triple separately. Test global uniqueness too."""
    n = 8
    seen = set()
    h = walsh(n)
    for a, b in product(range(1, n), repeat=2):
        if dot(a, b):
            continue
        sites = {(0, j) for j in range(n) if not dot(a, j)}
        sites |= {(i, 0) for i in range(n) if not dot(i, b)}
        sites.add((a, b))
        assert len(sites) == n and frozenset(sites) not in seen
        seen.add(frozenset(sites))
        mask = tuple(sum(1 << j for j in range(n) if (i, j) in sites) for i in range(n))
        assert mask not in trade_masks
        # A triple avoiding line 0 still has its original Walsh repair.
        missing = {(d, i, j) for d in (0, 1) for i, j in combinations(range(1, n), 2)}
        for changes in product(range(2), repeat=n):
            rows, cols = list(h), list(h)
            for (i, j), change in zip(sorted(sites), changes):
                rows[i] ^= change << j
                cols[j] ^= change << i
            assert orthogonal(rows) == (not any(changes))
            if changes[0]:  # the center comes first in sorted order
                for d, i, j in missing.copy():
                    board = (rows, cols)[d]
                    if all((board[x] ^ board[y]).bit_count() == 4
                           for x, y in ((0, i), (0, j), (i, j))):
                        missing.remove((d, i, j))
        assert not missing
    assert len(seen) == 21
    print("Order 8: 21 distinct crosses. Each has one completion, yet the wrong")
    print("center sign admits a separate repair for every row and column triple.")


if __name__ == "__main__":
    families = [maps(m) for m in range(4)]
    print("Admissible maps q in dimensions 0 to 3:", [len(f) for f in families])
    crosses(trades(3, families))
    trades(4, families)
