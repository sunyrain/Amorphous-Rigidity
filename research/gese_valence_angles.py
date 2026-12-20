"""Angle-sensitive negative tests on Antipas's archived GeSe4 positions.

All candidate and angle decisions use integers and proved rational brackets.
No cutoff is inferred as a physical bond criterion. See GESE_VALENCE_ANGLES.md.
Run with Python >= 3.10 and the compiled research/gese_partition.cpp solver.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path
import argparse
import json

if __package__:
    from . import gese_partition as gp, gese_valence_positive as vp
else:
    import gese_partition as gp
    import gese_valence_positive as vp

BROAD = (60, 150)
SCALE = 10**12
CASES = [
    (2_900_000, BROAD, BROAD, 'leaf'),
    (2_950_000, BROAD, BROAD, 'leaf'),
    (3_000_000, BROAD, BROAD, 'demand'),
    (3_100_000, (70, 150), (70, 150), 'demand'),
    (3_260_000, (70, 140), (90, 130), 'demand'),
    (3_332_402, (75, 135), (90, 130), 'demand'),
]


@lru_cache(None)
def pi0():
    def atan_bounds(m):
        a = sum(F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(16))
        return a, a+F(1, 33*m**33)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    p = F(3141592653589793238, 10**18)
    assert p < 16*a-4*d < 16*b-4*c < p+F(1, 10**18)
    return p


@lru_cache(None)
def bracket(deg):
    """Enclose cos(deg) in rational endpoints scaled by SCALE."""
    if deg == 60:
        return SCALE//2, SCALE//2
    if deg == 90:
        return 0, 0
    assert 0 < deg < 180
    x = pi0()*deg/180
    v = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(19))
    err = F(1, 10**18) + x**38/factorial(38)
    q = int((v-err)*SCALE//1)
    assert q+1 > (v+err)*SCALE > q
    return q, q+1


def cmp_cos(dot, prod, q):
    """Sign of dot/sqrt(prod) minus q/SCALE."""
    if q < 0:
        return -cmp_cos(-dot, prod, -q)
    if dot < 0:
        return -1
    a = dot**2*SCALE**2 - q**2*prod
    return int(a > 0)-int(a < 0)


def compare(dot, prod, deg):
    a, b = bracket(deg)
    u, v = cmp_cos(dot, prod, a), cmp_cos(dot, prod, b)
    assert u == v, (dot, prod, deg)
    return u


def compatible(x, y, bounds):
    dot, prod = gp.dot(x, y), gp.dot(x, x)*gp.dot(y, y)
    assert prod > 0
    return compare(dot, prod, bounds[0]) <= 0 and compare(dot, prod, bounds[1]) >= 0


@lru_cache(None)
def positions(image):
    c = gp.antipas(image)
    cand = gp.contacts(c, max(r for r, *_ in CASES))
    assert cand[0][0] > 2_080_000**2
    # For a true angle change, 2 arcsin(0.25 / 2.08) < 14 degrees.
    x = pi0()*7/180
    assert x-x**3/6 > F(25, 208)
    return c, cand


def template(image, radius, se=BROAD, ge=BROAD):
    c, allrows = positions(image)
    b = [r for r in allrows if r[0] <= radius**2]
    directed = defaultdict(dict)
    for t, (sq, i, j, h) in enumerate(b):
        v = gp.add(gp.sub(c.x[j], c.x[i]), gp.lift(c.box, h))
        assert gp.dot(v, v) == sq
        assert i < j and j not in directed[i]
        # Each physical candidate is rooted at the cell of its lower ID.
        directed[i][j] = (v, t, gp.ZERO)
        directed[j][i] = (gp.times(-1, v), t, h)
    good, conflicts = set(), []
    for i, D in directed.items():
        for j, k in combinations(D, 2):
            x, t, a = D[j]
            y, u, h = D[k]
            if compatible(x, y, ge if c.ge[i] else se):
                good.add((i, j, k))
                good.add((i, k, j))
            else:
                conflicts.append((i, t, u, gp.sub(a, h)))
    return c, b, directed, good, conflicts


def leaf_shadow(b, directed, good):
    """Remove arms with no compatible partner by synchronous rounds."""
    arcs = {(i, j) for i, nbrs in directed.items() for j in nbrs}
    count = 0
    while True:
        eligible = {(i, j) for i, j in arcs
                    if any((i, k) in arcs and (i, j, k) in good for k in directed[i])}
        new = {(i, j) for i, j in eligible if (j, i) in eligible}
        if new == arcs:
            break
        count += 1
        arcs = new
    return [e for e in b if (e[1], e[2]) in arcs], count


def stars(directed, good):
    choices = {}
    for i, D in directed.items():
        values = [W for size in range(2, len(D)+1) for W in combinations(D, size)
                  if all((i, j, k) in good for j, k in combinations(W, 2))]
        if values:
            choices[i] = values
    return choices


def demand_shadow(b, directed, good):
    """Iterate one-sided cut deficits. Missing arc means an impossible arm."""
    eligible = stars(directed, good)
    msg = {(i, j): 0 for i, choices in eligible.items() for W in choices for j in W}
    rounds = 0
    while True:
        update, possible = {}, {}
        for i, choices in eligible.items():
            kept = []
            for W in choices:
                residuals = [5-msg.get((j, i), 6) for j in W]
                s = sum(residuals)
                if min(residuals) < 0 or s < 6:
                    continue
                kept.append(W)
                for j, a in zip(W, residuals):
                    d = max(0, 6-s+a)
                    if d < update.get((i, j), 6):
                        update[i, j] = d
            if kept:
                possible[i] = kept
        assert all(msg.get(e, 6) <= t <= 5 for e, t in update.items())
        if update == msg:
            break
        rounds += 1
        msg, eligible = update, possible
    assert all((j, i) in msg for i, j in msg)
    return [e for e in b if (e[1], e[2]) in msg], rounds


def check_shadow(exe, image, radius, se, ge, kind):
    c, b, D, good, _ = template(image, radius, se, ge)
    filter_graph = {'leaf': leaf_shadow, 'demand': demand_shadow}[kind]
    kept, rounds = filter_graph(b, D, good)
    active = {i for _, u, v, _ in kept for i in (u, v)}
    parts = list(gp.connected(active, [(u, v, g) for _, u, v, g in kept]))
    wraps = [len(B) for B, _, gains in parts if gains]
    cert = gp.certify(exe, c, kept)
    assert not cert.pinned and not cert.locked
    info = dict(radius=radius, box=c.name, se=se, ge=ge, kind=kind,
                total=len(b), GeGe=sum(c.ge[j] for _, _, j, _ in b), rounds=rounds,
                retained=len(kept), vertices=len(active), components=len(parts),
                largest=max(len(B) for B, _, _ in parts), wraps=wraps,
                laurent_rank=cert.rank, blocks=len(cert.blocks), cross=cert.cross)
    if kind == 'leaf':
        _, bars = gp.stars_bars(c, kept)
        r0, _ = vp.bar_rank(exe, c, bars, False)
        r6, _ = vp.bar_rank(exe, c, bars, True)
        assert r0 == r6 == cert.rank
        info.update(fixed_rank=r0, strain_rank=r6)
    return info


def component_value(adj, price):
    """Independent set size and the price-supported deletion cardinalities."""
    @lru_cache(None)
    def alpha(U):
        if not U:
            return 0
        i = max((i for i in range(len(adj)) if U >> i & 1),
                key=lambda i: (adj[i] & U).bit_count())
        if not (adj[i] & U):
            return U.bit_count()
        V = U ^ (1 << i)
        return max(alpha(V), 1+alpha(V & ~adj[i]))

    @lru_cache(None)
    def loss(U):
        # Bit k records whether an optimum can delete exactly k contacts.
        costs = [(sum((a & U).bit_count() for i, a in enumerate(adj)
                      if U >> i & 1)//2, 1)]
        for i, a in enumerate(adj):
            if U >> i & 1 and (a & U).bit_count() >= price:
                cost, bits = loss(U ^ (1 << i))
                costs.append((cost+price, bits << 1))
        best = min(v for v, _ in costs)
        mask = 0
        for v, options in costs:
            if v == best:
                mask |= options
        return best, mask
    full = (1 << len(adj))-1
    return alpha(full), *loss(full)


def conflict_counts(image, radius, target=3600):
    """Exact maximum compatible density and two separate fixed-density minima."""
    c, b, D, good, C = template(image, radius)
    count = len(b)-target
    assert count >= 0
    adj = defaultdict(set)
    bad = Counter()
    dest = Counter()
    for i, u, v, h in C:
        adj[u].add(v)
        adj[v].add(u)
        bad[i] += 1
        dest[i, u] += 1
        dest[i, v] += 1
    assert 2*len(C) == sum(map(len, adj.values()))
    parts = list(gp.connected(range(len(b)), [(u, v, h) for i, u, v, h in C]))
    assert not any(cycles for B, P, cycles in parts)
    price, maximum, cost, mask = 3, 0, 0, 1
    for B, _, _ in parts:
        idx = {v: k for k, v in enumerate(B)}
        alpha, z, options = component_value(
            tuple(sum(1 << idx[j] for j in adj[i]) for i in B), price)
        maximum += alpha
        cost += z
        new = 0
        for i in range(options.bit_length()):
            if options >> i & 1:
                new |= mask << i
        mask = new
    assert mask >> count & 1
    covered = set()
    for t, (_, i, j, _) in enumerate(b):
        if i in covered or j in covered:
            continue
        if bad[i] and bad[j] and bad[i] == dest[i, t] and bad[j] == dest[j, t]:
            covered.update((i, j))
    assert len(covered) >= 2*count
    return dict(radius=radius, box=c.name, total=len(b), pairs=len(C)+len(good)//2,
                violations=len(C), centers=len(bad), components=len(parts),
                largest=max(len(B) for B, _, _ in parts), max_eligible=maximum,
                price=price, cost=cost, min_defects=cost-price*count,
                min_bad_centers=len(bad)-2*count, simultaneous=len(covered)//2)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('solver', type=Path)
    args = ap.parse_args()
    for image in (False, True):
        for r in (2_900_000, 2_950_000, 3_000_000):
            print(json.dumps(conflict_counts(image, r)))
        for case in CASES:
            print(json.dumps(check_shadow(args.solver.resolve(), image, *case)))


if __name__ == '__main__':
    main()
