"""Exhaust the smallest pinned unit defects in the 653-cell model.

Exact integer coordinates only. Details and interpretation are in
CHEMICAL_STABILITY_MOTIFS.md. No data fitting or geometry relaxation.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations

if __package__:
    from . import chemical_stability_cut as cut
else:
    import chemical_stability_cut as cut


def positive_routes():
    """All nonempty relaxed paths at cost <=254 with positive score."""
    limit = 254
    n = limit//2
    costs = [[cut.layer_floor(max(a, b), abs(a-b)) for b in range(n+1)]
             for a in range(n+1)]

    @lru_cache(None)
    def best(k, x, enter):
        states = range(min(n, (k+x)//2)+1)
        if enter:
            return max((best(k-costs[x][y], y, False)-costs[x][y]
                        for y in states if x+y and costs[x][y]+y <= k),
                       default=-(n+1)*limit-1)
        return max(0, max(best(k-abs(x-y), y, True)+min(x, y)
                          for y in states))

    def walk(k, x, enter, target, history):
        if not enter and target <= 0 and history:
            yield history
        for y in range(min(n, (k+x)//2)+1):
            if enter and not (x+y):
                continue
            cost = costs[x][y] if enter else abs(x-y)
            new = target + (cost if enter else -min(x, y))
            if cost+y <= k and best(k-cost, y, not enter) >= new:
                step = ((x, y, cost),) if enter else ()
                yield from walk(k-cost, y, not enter, new, history+step)

    assert best(limit, 0, False) == 1
    return tuple(walk(limit, 0, False, 1, ()))


def path_cost(path):
    steps = sum(abs(u[1]-v[0]) for u, v in zip(((0, 0),)+path, path+((0, 0),)))
    return sum(length for _, _, length in path)+steps


def layer_options(b, a, length):
    """Area bound, signed species mismatch and all cut counts."""
    m = max(a, b)
    assert a*b > 0 and length >= 4
    assert 7*(4*m-5) > (length-4)**2  # exclude split patches and holes
    total_cap = length**2//14
    for alpha in range(a, total_cap-b+1):
        for beta in range(b, total_cap-alpha+1):
            delta = alpha-beta
            bonus = abs(delta-(a-b))
            lower = abs(a-b)+bonus
            for i in range(lower, length+1, 2):
                for j in range(abs(delta), (length-i-bonus)//2+1, 2):
                    for k in range(lower, (length-i-2*j-bonus)//2+1, 2):
                        gap = i*j+j*k+k*i-delta**2-2*(alpha+beta)
                        if gap < 0:
                            continue
                        assert gap in (0, 4, 8)
                        yield i, j, k, delta, alpha-a, beta-b, gap//4


# Oriented unit segments in the affine plane x=-z2, y=z1.
DIR = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))
DET = tuple(tuple(a*d-b*c for c, d in DIR) for a, b in DIR)


def rotate_min(word):
    return min(word[i:]+word[:i] for i in range(len(word))
               if word[i] == min(word))


@lru_cache(None)
def unsort(word, loss):
    """Move one step past a following substring at each recursive call.

    The area drop is the sum of determinants against that substring.
    Cyclic rotation allows both an operation and its inverse here.
    """
    if loss == 0:
        return {word}
    out = set()
    for r in range(len(word)):
        w = word[r:]+word[:r]
        s = 0
        for j in range(1, len(w)-1):
            s += DET[w[0]][w[j]]
            if 0 < s <= loss:
                new = w[1:j+1]+w[:1]+w[j+1:]
                out.update(unsort(rotate_min(new), loss-s))
    return out


def polygon_cells(word):
    """Read integer winding numbers on barycentres, y never integral."""
    x = y = 0
    spans = defaultdict(list)
    for idx in word:
        dx, dy = DIR[idx]
        if dy:
            row = min(y, y+dy)
            for t in range(2):
                xx = 3*x+dx*(1+t+3*(row-y))*dy
                spans[row, t].append((xx, dy))
        x += dx
        y += dy
    assert x == y == 0
    data = [set(), set()]
    for (row, t), cuts in spans.items():
        left, right = min(cuts)[0]//3, max(cuts)[0]//3
        for a in range(left, right+1):
            num = sum(v for xx, v in cuts if xx > 3*a+2-t)
            if num not in (0, 1):
                return None
            if num:
                data[t].add((a, row))
    if not all(data):
        return None
    x0 = min(min(a for a, b in m) for m in data)
    y0 = min(min(b for a, b in m) for m in data)
    return tuple(frozenset((a-x0, b-y0) for a, b in m) for m in data)


@lru_cache(None)
def patches(i, j, k, delta, loss):
    lengths = ((i+delta)//2, (k-delta)//2, (j+delta)//2,
               (i-delta)//2, (k+delta)//2, (j-delta)//2)
    word = rotate_min(tuple(h for h, z in enumerate(lengths) for _ in range(z)))
    out = set()
    for w in unsort(word, loss):
        data = polygon_cells(w)
        if data is None:
            continue
        A, B = data
        counts = tuple(len({(x+dx, y+dy) for x, y in A} ^ B)
                       for dx, dy in ((0, -1), (1, 0), (0, 0)))
        if counts == (i, j, k) and len(A)-len(B) == delta:
            out.add(data)
    return out


@lru_cache(None)
def layers(b, a, length):
    """All compatible patches, including candidate non-T columns."""
    out = set()
    for i, j, k, delta, da, db, loss in layer_options(b, a, length):
        for A, B in patches(i, j, k, delta, loss):
            if len(A) != a+da or len(B) != b+db:
                continue
            xs = {x for x, y in A | B}
            possible = {x for x in xs if sum(z == x for z, y in A) <= da
                        and sum(z == x for z, y in B) <= db}
            for n in range(min(len(possible), da+db)+1):
                for non_t in combinations(possible, n):
                    ta = frozenset((x, y) for x, y in A if x not in non_t)
                    tb = frozenset((x, y) for x, y in B if x not in non_t)
                    if len(ta) != a or len(tb) != b:
                        continue
                    diff = {(x, y-1) for x, y in A} ^ B
                    if sum(x in non_t for x, y in diff) != length-i-2*j-2*k:
                        continue
                    # This is checked by enumeration rather than imposed.
                    assert not non_t
                    out.add((ta, tb))
    return out


def extents(points):
    return tuple(f(p) for p in zip(*points) for f in (min, max))


def align(A, B):
    """All shifts of B giving intersection size min(|A|,|B|)."""
    if len(A) < len(B):
        for u, v in align(B, A):
            yield -u, -v
        return
    x, X, y, Y = extents(A)
    z, Z, w, W = extents(B)
    for u in range(x-z, X-Z+1):
        for v in range(y-w, Y-W+1):
            if all((a+u, b+v) in A for a, b in B):
                yield u, v


def stack(path, chosen=()):
    if not path:
        yield chosen
        return
    for A, B in layers(*path[0]):
        if not chosen:
            yield from stack(path[1:], ((A, B),))
            continue
        for u, v in align(chosen[-1][0], B):
            pair = tuple(frozenset((x+u, y+v) for x, y in P) for P in (A, B))
            yield from stack(path[1:], chosen+(pair,))


def original_graph(chosen):
    """Normalize translation of the vertex set and check graph capacity."""
    cells = [(x, y, h-t, t) for h, pair in enumerate(chosen)
             for t, points in enumerate(pair) for x, y in points]
    x0, y0, h0 = (min(v) for v in list(zip(*cells))[:3])
    vertices = frozenset((t, y-y0, x0-x, h-h0+x-x0-y+y0) for x, y, h, t in cells)
    marks = frozenset(z[1:] for z in vertices)
    assert len(marks) == 255
    assert cut.measure(vertices)["pinned_deficit"] == 1
    return marks, vertices


@lru_cache(None)
def catalogue():
    templates = defaultdict(set)
    for path in positive_routes():
        for chosen in stack(path):
            marks, vertices = original_graph(chosen)
            templates[marks].add(vertices)
    return dict(templates)


def width(marks):
    columns = {-z[1] for z in marks}
    assert columns == set(range(len(columns)))
    return len(columns)


def period_count(types):
    """Number of distinct minimal mark sets per primitive period volume."""
    assert len(types) == 653 and sum(t == "T" for t in types) == 265
    widths = Counter(map(width, catalogue()))
    return sum(count * sum(all(types[(i+j) % 653] == "T" for j in range(w))
                           for i in range(653)) for w, count in widths.items())


def main():
    paths = positive_routes()
    triples = {t for p in paths for t in p}
    options = [u for t in triples for u in layer_options(*t)]
    total_patches = sum(len(layers(*t)) for t in triples)
    print("Path costs:", sorted(Counter(map(path_cost, paths)).items()))
    print("Layer triples, options and valid patches:",
          len(triples), len(options), total_patches)
    print("Area losses:", sorted(Counter(v[-1] for v in options).items()))
    templates = catalogue()
    print("Vertex sets and distinct mark sets:", sum(map(len, templates.values())),
          len(templates))
    print("Witness multiplicities:", sorted(Counter(map(len, templates.values())).items()))
    print("T widths:", sorted(Counter(map(width, templates)).items()))
    print("Count for one run of 265 T rows:", period_count("T"*265+"D"*194+"R"*194))


if __name__ == "__main__":
    main()
