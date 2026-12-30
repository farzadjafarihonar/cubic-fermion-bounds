"""Cross-check the three Problem 4 certificates with Python's standard library.

The only index file is representatives.txt, one line per original type.
Three digits mean center letter, partner number (zero if absent), partner letter.
An independent enumeration must find exactly these equivalence classes.
Run python -I verify.py from any directory. No web, Node.js or LP solver needed.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations, combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

AXES = (1, 2, 3)
PERMS = tuple((0, *p) for p in permutations(AXES))


def require(test, message):
    if not test:
        raise ValueError(message)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def line_inverse(adj):
    """Propagate stars from one incident pair per component.

    If a bond belongs to star S, the rest of its neighbors must be the
    other star minus the bond itself. A triangle-free simple preimage
    determines the seed star as the closed-neighborhood intersection.
    """
    n = len(adj)
    K = [adj[i] | 1 << i for i in range(n)]
    ends = [None] * n
    graph = defaultdict(set)
    for start in range(n):
        if ends[start] is not None:
            continue
        if not adj[start]:
            ends[start] = (1, 1)
            continue
        neighbor = (adj[start] & -adj[start]).bit_length() - 1
        todo = [(start, K[start] & K[neighbor])]
        seen = {}
        while todo:
            i, a = todo.pop()
            if i in seen:
                if a not in seen[i]:
                    return
                continue
            if (a & K[i]) != a or not a & (1 << i):
                return
            b = (K[i] ^ a) | (1 << i)
            if a.bit_count() > 6 or b.bit_count() > 6 or a == b or b in graph[a]:
                return
            seen[i] = (a, b)
            ends[i] = (a.bit_count(), b.bit_count())
            graph[a].add(b)
            graph[b].add(a)
            for s in (a, b):
                for v in bits(s ^ (1 << i)):
                    todo.append((v, s))
    colors = {}
    for u in graph:
        if u not in colors:
            todo = [u]
            colors[u] = 0
            while todo:
                a = todo.pop()
                for b in graph[a]:
                    if b in colors:
                        if colors[a] == colors[b]:
                            return
                    else:
                        colors[b] = 1 - colors[a]
                        todo.append(b)
        common = Counter(v for k in graph[u] for v in graph[k])
        if any(c > 2 and v != u for v, c in common.items()):
            return
    return tuple(ends)


@lru_cache(maxsize=24000)
def degrees(adj, count):
    if 0 in adj[:count]:
        return
    ends = line_inverse(adj)
    if ends is None:
        return
    freq = Counter(v for pair in ends[:count] for v in pair)
    return tuple(freq[i] for i in range(1, 7))


def adjacency(rows):
    # XOR the edge sets contributed by individual Pauli columns.
    A = [0] * len(rows)
    columns = defaultdict(list)
    for i, (x, p, y) in enumerate(rows):
        columns[0].append((i, x))
        if p:
            columns[p].append((i, y))
    for col in columns.values():
        for (i, a), (j, b) in combinations(col, 2):
            if a != b:
                A[i] ^= 1 << j
                A[j] ^= 1 << i
    return tuple(A)

def name(rows):
    # For each partner encode each axis by the base-3 multiplicities of
    # the three center letters in that column. No count can exceed two.
    keys = []
    for perm in PERMS:
        single = 0
        parts = defaultdict(lambda: [0, 0, 0])
        for a, b, c in rows:
            digit = 3 ** (perm[a] - 1)
            if b:
                parts[b][c - 1] += digit
            else:
                single += digit
        keys.append((single, tuple(sorted(tuple(sorted(t)) for t in parts.values()))))
    return min(keys)


def enumerate_types():
    # Begin with every two-row choice with different center letters,
    # including all ways of sharing or not sharing a partner.
    layer = {}
    for u, v in product((0, 1, 2), repeat=2):
        seed = ((1, u, int(bool(u))), (2, v, int(bool(v))))
        layer[name(seed)] = seed
        if u == v and u:
            trial = (seed[0], (2, v, 2))
            layer[name(trial)] = trial
    found = set()
    counts = []
    while layer:
        counts.append(len(layer))
        following, tried = {}, set()
        for key, rows in layer.items():
            A = adjacency(rows)
            if all(p or A[i] for i, (_, p, _) in enumerate(rows)):
                found.add(key)
            for p in (0, *sorted({v for _, v, _ in rows if v}), max(v for _, v, _ in rows) + 1):
                for a, c in product(AXES, AXES if p else (0,)):
                    new = (a, p, c)
                    if rows.count(new) == 2:
                        continue
                    enlarged = (*rows, new)
                    k = name(enlarged)
                    if k not in tried:
                        tried.add(k)
                        if line_inverse(adjacency(enlarged)) is not None:
                            following[k] = enlarged
        layer = following
    print('Independent type counts from two rows:', counts, flush=True)
    return found


def slot(rows, p):
    # Core lexicographically sorted as (letter at A, letter at B).
    core = sorted((x, z) for x, y, z in rows if y == p)
    rest = tuple(row for row in rows if row[1] != p)
    mat = adjacency(tuple((a, p, b) for a, b in core) + rest)
    others = defaultdict(list)
    for i, (_, partner, letter) in enumerate(rest):
        if partner:
            others[partner].append((i, letter))
    return tuple(core), mat, len(rest), tuple(tuple(v) for v in others.values())


@lru_cache(maxsize=16384)
def orientations(left, right):
    if len(left) != len(right):
        return ()
    possible = set()
    for f, g in product(PERMS, repeat=2):
        mapped = sorted((f[b], g[a], k) for k, (a, b) in enumerate(right))
        if tuple((a, b) for a, b, _ in mapped) == left:
            possible.add(tuple(k for _, _, k in mapped))
    return tuple(possible)


@lru_cache(maxsize=2048)
def patterns(a, b):
    # Test all injections of colors when matching one pair of partners.
    return {tuple((i, j) for i, x in a for j, y in b if p[x] != y) for p in PERMS}


def overlays(left, right):
    # All cross graphs from arbitrary partial bijections, including empty.
    if not left or not right:
        yield ()
        return
    yield from overlays(left[1:], right)
    for j, block in enumerate(right):
        options = patterns(left[0], block)
        for tail in overlays(left[1:], right[:j] + right[j+1:]):
            for es in options:
                if es:
                    yield es + tail

def join(left, right):
    L, X, m, A = left
    R, Y, n, B = right
    c = len(L)
    alignment = orientations(L, R)
    if not alignment:
        return
    for order in alignment:
        # Keep left indices. Move right-only row numbers past the left rows.
        mapping = [order.index(i) for i in range(c)] + list(range(c+m, c+m+n))
        base = list(X) + [0] * n
        for i, mask in enumerate(Y):
            base[mapping[i]] |= sum(1 << mapping[j] for j in bits(mask))
        if 0 in base[:c]:
            continue
        for cross in overlays(A, B):
            adj = base[:]
            for i, j in cross:
                adj[c+i] |= 1 << (c+m+j)
                adj[c+m+j] |= 1 << (c+i)
            yield degrees(tuple(adj), c)


def build():
    raw = (HERE / 'representatives.txt').read_text(encoding='utf-8').splitlines()
    reps = [tuple(tuple(map(int, row)) for row in line.split()) for line in raw]
    labels = {name(r) for r in reps}
    require(len(labels) == len(reps) and labels == enumerate_types(), 'type coverage')
    slots, nodes = [], []
    for rows in reps:
        require(max(Counter(rows).values()) <= 2, 'multiplicity')
        singles = sorted(rows, key=lambda row: row[1])
        vec = degrees(adjacency(singles), sum(not w[1] for w in rows))
        require(vec is not None, 'singleton reconstruction')
        first = len(slots)
        for k in sorted({p for _, p, _ in rows if p}):
            slots.append(slot(rows, k))
        nodes.append((range(first, len(slots)), vec))
    print('Types and slots:', len(nodes), len(slots), flush=True)
    links = set()
    trials = 0
    for i, left in enumerate(slots):
        for j in range(i, len(slots)):
            for d in join(left, slots[j]):
                trials += 1
                if d is not None:
                    links.add((i, j, d))
    print('Joins tested and distinct links:', trials, len(links), flush=True)
    require(len(links) == 9325, 'link count')
    return nodes, links, len(slots)


def fixed_point(nodes, links):
    while True:
        supported = {x for i, j, _ in links for x in (i, j)}
        live = [(ids, d) for ids, d in nodes if all(k in supported for k in ids)]
        survived = {k for ids, _ in live for k in ids}
        pairs = {(i, j, d) for i, j, d in links if i in survived and j in survived}
        if len(live) == len(nodes) and len(links) == len(pairs):
            return live, pairs
        nodes, links = live, pairs

def check(nodes, links, n, filename, c, budget, tight):
    values = json.loads((HERE / filename).read_text(encoding='utf-8'))
    require(len(values) == n and all(type(t) == int for t in values), 'potentials')
    def cost(d):
        return sum(a * b for a, b in zip(c, d, strict=True))
    def slack(ids, d):
        return budget - cost(d) - sum(values[i] for i in ids)
    def margin(i, j, d):
        return values[i] + values[j] - cost(d)
    require(min(slack(*t) for t in nodes) >= 0, 'type inequality')
    require(min(margin(*l) for l in links) >= 0, 'link inequality')
    equality = [t for t in nodes if slack(*t) == 0]
    equal_pairs = {l for l in links if margin(*l) == 0}
    require((len(equality), len(equal_pairs)) == tight, 'tight counts')
    print(filename, 'passed. Tight types and links:', tight, flush=True)
    if not budget:
        reduced, pairs = fixed_point(equality, equal_pairs)
        require((len(reduced), len(pairs)) == (12, 73), 'equality pruning')
        print('Structural equality types and links:', len(reduced), len(pairs))
    total = [0] + [i * x for i, x in enumerate(c, 1)]
    require(c[0] <= 0, 'isolated edge')
    for k in range(7):
        require(total[k] + total[6-k] == budget, 'full split')
        if filename == 'partial.json':
            for j in range(7-k):
                require(total[k] + total[j] >= budget-60*(6-k-j), 'partial split')
        if not budget and k:
            require(total[k-1]-total[k] >= -24, 'one-edge removal')


if __name__ == '__main__':
    all_nodes, all_links, count = build()
    nodes, links = fixed_point(all_nodes, all_links)
    print('Surviving types and links:', len(nodes), len(links))
    require((len(nodes), len(links), count) == (389, 8665, 917), 'counts')
    check(nodes, links, count, 'certificate.json', (-9, -3, 1, 3, 3, 1), 6, (268, 1289))
    check(nodes, links, count, 'structure.json', (-30, -12, 0, 6, 6, 0), 0, (249, 2945))
    check(nodes, links, count, 'partial.json', (0, 30, 40, 45, 48, 40), 240, (184, 4837))
    print('PASS')
