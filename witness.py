"""Finite checks for the 4+2 example. Run with Python 3.10+ without -O."""
from collections import Counter
from itertools import combinations, pairwise, product


# A Pauli (x,z,k) means i**k X**x Z**z, with bit masks x,z.
def multiply(a, b):
    x, z, k = a
    y, w, h = b
    return x ^ y, z ^ w, (k + h + 2 * (z & y).bit_count()) % 4


def anticommute(a, b):
    return ((a[0] & b[1]) ^ (a[1] & b[0])).bit_count() % 2


def weight(a):
    return (a[0] | a[1]).bit_count()


def verify(side=6):
    assert side >= 6 and side % 6 == 0
    sites = list(product(range(side), repeat=3))
    n = len(sites)
    data = {v: 1 << j for j, v in enumerate(sites)}
    aux = {v: data[v] << n for v in sites}
    parity = {v: (0, data[v], 0) for v in sites}

    def step(v, axis, sign=1):
        return tuple((x + sign * (j == axis % 3)) % side for j, x in enumerate(v))

    def successor(v):
        return step(v, sum(v))

    low = {v: step(successor(v), sum(v) - 1, -1) for v in sites}
    assert set(low.values()) == set(sites)
    edges = {}
    splits = {v: Counter() for v in sites}
    for u in sites:
        v = successor(u)
        # Row fields give the two data sites, four letters and sign exponent.
        for a, b, letters, sign in ((u, v, "XXXY", 0),
                                     (u, low[v], "XYXX", 2),
                                     (low[u], v, "YXYY", 0)):
            bits = data[a], data[b], aux[u], aux[v]
            z = sum(q for q, letter in zip(bits, letters) if letter == "Y")
            bond = sum(bits), z, (sign + letters.count("Y")) % 4
            assert (a, b) not in edges
            edges[a, b] = bond
            splits[a][letters[0]] += 1
            splits[b][letters[1]] += 1

    assert set(edges) == {(v, step(v, j)) for v in sites for j in range(3)}
    assert all(c == Counter(X=4, Y=2) for c in splits.values())
    for (a, b), bond in edges.items():
        assert multiply(bond, bond) == (0, 0, 0)
        assert all(anticommute(bond, p) == (v in (a, b)) for v, p in parity.items())
        for mask in (0, data[a], data[b], data[a] | data[b]):
            assert weight(multiply(bond, (0, mask, 0))) == 4
    for (e, a), (f, b) in combinations(edges.items(), 2):
        assert anticommute(a, b) == bool(set(e).intersection(f))

    def loop(path):
        result = 0, 0, len(path) % 4
        for u, v in pairwise(path + [path[0]]):
            if (u, v) in edges:
                bond = edges[u, v]
            else:
                x, z, k = edges[v, u]
                bond = x, z, (k + 2) % 4
            result = multiply(result, bond)
        return result

    for u in sites:
        v = successor(u)
        assert loop([u, v, successor(v), low[v]]) == (0, 0, 0)
    print(f"{n} sites, {len(edges)} bonds, 4+2 splits, weights and commutations OK")
    print(f"All {n} designated squares give +I")

    # Separate finite test. Signed elimination rejects a scalar other than +I.
    basis = {}

    def include(check):
        assert multiply(check, check) == (0, 0, 0)
        assert all(not anticommute(check, bond) for bond in edges.values())
        assert all(not anticommute(check, p) for p in parity.values())
        while check[0] or check[1]:
            pivot = (check[0] | (check[1] << (2 * n))).bit_length()
            if pivot not in basis:
                basis[pivot] = check
                return
            check = multiply(check, basis[pivot])
        assert check == (0, 0, 0)

    for v in sites:
        for j, k in combinations(range(3), 2):
            include(loop([v, step(v, j), step(step(v, j), k), step(v, k)]))
    local_rank = len(basis)
    for j in range(3):
        include(loop([step((0, 0, 0), j, t) for t in range(side)]))
    print(f"Signed checks consistent. Ranks {local_rank} local, {len(basis)} with windings")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    verify()
