"""Integer certificates for CHEMICAL_STABILITY_CUT.md.

Here a mark changes one T edge in direction 0. The first calculation
only uses a relaxation of layer geometry. The last two examples are
actual vertex sets in the diamond graph, checked in graph coordinates.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


def tangent(r, a, c, h):
    """Minimum over real u of h*u^2+c*(u+r*(2/a-u/a^2))."""
    a, c, h = Q(a), Q(c), Q(h)
    return 2*c*r/a - (c*(1-r/a**2))**2/(4*h)


def elementary():
    assert min(384*r-(2*r+12)**2 for r in (1, 83)) > 0
    assert Q(89, 10)**2 < 80
    for r, a in ((84, 5), (155, 6)):
        assert tangent(r, a, Q(89, 10), 2) > max(r+155, 2*r+12)
    assert tangent(268, 6, 8, 4) > 2*268+12


def layer_floor(m, d):
    """Lower bound on half the layer cut. m=max(a,b), d=abs(a-b)."""
    assert 0 <= d <= m
    if not m:
        return 0
    h = min(
        abs(d-D) + max(3*d, 1 + isqrt(7*(4*m+D*D-2*D)-1))
        for D in range(d+2)
    )
    # L is congruent modulo 2 to the number of T direction-1 cuts.
    return h + (h-d) % 2


def cycle_scores(limit, forbid_pair=False):
    """Maximum relaxed surplus at each exact cost for a nontrivial cycle.

    A vertical step a -> b costs |a-b| and earns min(a,b).
    A layer b -> a costs L and earns -L. Two consecutive vertical
    steps through an empty layer can be replaced by a direct step.
    A return to 0 is read immediately after a vertical step.
    With forbid_pair, retain a flag for a preceding (51,51) layer
    and do not permit two such layers in immediate succession.
    """
    n = limit//2
    states = range(n+1)
    flags = range(1+int(forbid_pair))
    layers = [[layer_floor(max(a, b), abs(a-b)) for b in states]
              for a in states]

    def table():
        return [[[None]*(n+1) for _ in flags] for _ in range(limit+1)]

    after_layer, after_vertical = table(), table()
    after_layer[0][0][0] = 0
    for s in range(limit+1):
        for f in flags:
            for a, value in enumerate(after_layer[s][f]):
                if value is None:
                    continue
                for b in states:
                    cost = s + abs(a-b)
                    if cost <= limit:
                        new = value + min(a, b)
                        old = after_vertical[cost][f][b]
                        if old is None or old < new:
                            after_vertical[cost][f][b] = new
            for b, value in enumerate(after_vertical[s][f]):
                if value is None:
                    continue
                for a, length in enumerate(layers[b]):
                    cost = s + length
                    if length > 0 and cost <= limit:
                        special = int(forbid_pair and a == b == 51)
                        if special and f:
                            continue
                        new = value - length
                        old = after_layer[cost][special][a]
                        if old is None or old < new:
                            after_layer[cost][special][a] = new
    return [None] + [max((v[0] for v in row if v[0] is not None), default=None)
                     for row in after_vertical[1:]]


def first_ties():
    """All nonempty paths of cost <=248 and nonnegative score.

    This independent recursion works with the remaining budget. A state
    can always return to zero via a vertical step after a nonempty layer.
    Record the full layer sequence only for optimal suffixes.
    """
    limit = 248
    n = limit//2
    costs = [[layer_floor(max(a, b), abs(a-b)) for b in range(n+1)]
             for a in range(n+1)]

    @lru_cache(None)
    def best(k, x, enter):
        # Every transition costs at least the change in state.
        states = range(min(n, (k+x)//2)+1)
        if enter:  # layer transition x=b -> y=a, not both zero
            return max((best(k-costs[x][y], y, False)-costs[x][y]
                        for y in states if x+y and costs[x][y]+y <= k),
                       default=-(n+1)*limit-1)
        # A direct vertical return from x to 0 yields score 0.
        return max(0, max(best(k-abs(x-y), y, True)+min(x, y)
                          for y in states))

    def walk(k, x, enter, target, history):
        for y in range(min(n, (k+x)//2)+1):
            if enter and x+y == 0:
                continue
            cost = costs[x][y] if enter else abs(x-y)
            new = target + (cost if enter else -min(x, y))
            if cost+y <= k and best(k-cost, y, not enter) >= new:
                step = ((x, y, cost),) if enter else ()
                yield from walk(k-cost, y, not enter, new, history+step)
        if not enter and history and target <= 0:
            yield history

    assert best(limit, 0, False) == 0
    return tuple(walk(limit, 0, False, 0, ()))


def hexagon(i, j, k, delta):
    """Tags (x,y,t) of all cells in a lattice hexagon; t=0 for A."""
    assert all(h >= abs(delta) and (h-delta) % 2 == 0 for h in (i, j, k))
    sides = (((i+delta)//2, 0),
             ((k-delta)//2, (k-delta)//2),
             (0, (j+delta)//2),
             (-(i-delta)//2, 0),
             (-(k+delta)//2, -(k+delta)//2),
             (0, -(j-delta)//2))
    x = y = 0
    vertices = []
    for dx, dy in sides:
        vertices.append((x, y))
        x, y = x+dx, y+dy
    assert (x, y) == (0, 0)
    xs, ys = zip(*vertices)
    # Integer triples of barycentres. All bounding lines follow cell sides.
    return {(x, y, t)
            for x in range(min(xs), max(xs))
            for y in range(min(ys), max(ys))
            for t in (0, 1)
            if all((3*(y-b)+1+t)*dx >= (3*(x-a)+2-t)*dy
                   for (dx, dy), (a, b) in zip(sides, vertices))}


def cluster(n, i, j, k):
    """Original vertices (t,z1,z2,z3). Mapped by (x,y)=(-z2,z1)."""
    return {(t, y, -x, layer-t+x-y)
            for layer in range(n)
            for x, y, t in hexagon(i, j, k, n-1-2*layer)}


def neighbors(v):
    t, *z = v
    yield 1-t, *z
    for i in range(3):
        w = list(z)
        w[i] += 2*t-1
        yield 1-t, *w


def measure(vertices):
    """All touched direction-0 sites are T with Y=-1, all others neutral."""
    assert all(-264 <= v[2] <= 0 for v in vertices)
    marks = {v[1:] for v in vertices}
    boundary = [0]*4
    actual_inside_twice = 0
    weights = (1, 2, 4, 4)
    for v in vertices:
        for i, w in enumerate(neighbors(v)):
            if w in vertices:
                actual_inside_twice += weights[i]
            else:
                boundary[i] += 1
    assert actual_inside_twice % 2 == 0
    inside = actual_inside_twice//2
    cut = sum(b*w for b, w in zip(boundary, weights))
    return dict(units=len(vertices), marks=len(marks),
                inner=len(marks)-boundary[0], boundary=tuple(boundary),
                baseline=cut+boundary[0], cut=cut, inside=inside,
                pinned_deficit=6*len(vertices)-cut-inside)


def main():
    elementary()
    scores = cycle_scores(254)
    filtered = cycle_scores(253, forbid_pair=True)
    zero = next(i for i, v in enumerate(scores) if v is not None and v >= 0)
    plus = next(i for i, v in enumerate(scores) if v is not None and v > 0)
    print("First relaxed half-cuts (equality, positive surplus):", zero, plus)
    print("Maximum relaxed scores, costs 244..254:", scores[244:])
    print("Banning two consecutive (51,51) layers:", filtered[244:])
    assert max(v for v in scores if v is not None) == 1
    assert max(v for v in filtered if v is not None) == 0
    assert (zero, plus) == (248, 250)
    print("Relaxed paths at cost 248:", first_ties())
    for args in ((3, 18, 6, 6), (4, 19, 7, 3)):
        print(args, measure(cluster(*args)))


if __name__ == "__main__":
    main()
