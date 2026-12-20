"""Exact local checks for the 20% Q/P switch and k-wise blind channels.

Run as python3 -B research/hidden_channels.py. Integer and Fraction arithmetic,
apart from the far-right decimal digest. No simulation of infinite samples.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, isqrt
import json
if __package__:
    from . import periodic_case as c, periodic_geometry as pg
else:
    import periodic_case as c, periodic_geometry as pg


def channel_law(d, a=16):
    """Two distributions on numbers of vacancies (uniform given the number)."""
    if type(d) is not int or d < 1 or type(a) is not int or a < 2:
        raise ValueError("integer d>=1 and integer a>=2 required")
    nodes = [0, 1]+[a*i*i for i in range(1, d+1)]
    # Barycentric weights divided by the absolute weight at zero.
    weights = {0: Fraction(1)}
    for i in range(1, d+1):
        coef = Fraction(2*comb(2*d, d-i), (a*i*i-1)*comb(2*d, d))
        weights[a*i*i] = (-1)**(i+1)*coef
    weights[1] = -sum(weights.values())
    assert weights[1] < 0
    pos = {u: v for u, v in weights.items() if v > 0}
    neg = {u: -v for u, v in weights.items() if v < 0}
    assert set(pos) | set(neg) == set(nodes)
    mass = sum(pos.values())
    assert mass == sum(neg.values())
    if a == 16:
        assert mass < Fraction(19, 15)
    return nodes[-1], {u: v/mass for u, v in pos.items()}, {
        u: v/mass for u, v in neg.items()}


def sparse_law(d, a=64):
    """Extra node at 9 controls the first moment uniformly in d and a."""
    if type(d) is not int or d < 2 or type(a) is not int or a < 64:
        raise ValueError("integer d>=2 and integer a>=64 required")
    r = d-1
    weights = {0: Fraction(1), 9: Fraction(1, 8)}
    for i in range(1,r+1):
        z = a*i*i
        weights[9] *= Fraction(z, z-9)
        weights[z] = (-1)**i * Fraction(18*comb(2*r,r-i),
                                          (z-1)*(z-9)*comb(2*r,r))
    weights[1] = -sum(weights.values())
    assert weights[1] < 0
    pos = {u:v for u,v in weights.items() if v>0}
    neg = {u:-v for u,v in weights.items() if v<0}
    mass = sum(pos.values())
    assert mass == sum(neg.values()) < Fraction(6, 5)
    assert sum(u*v for u,v in pos.items()) < Fraction(9,4)
    return a*r*r, {u:v/mass for u,v in pos.items()}, {u:v/mass for u,v in neg.items()}


def pattern_prob(law, m, empty, filled):
    """Probability of one specified labelled pattern on distinct slots."""
    if min(empty, filled) < 0 or empty+filled > m:
        raise ValueError("bad pattern size")
    return sum(prob*Fraction(comb(u, empty)*comb(m-u, filled),
                             comb(m, empty+filled)*comb(empty+filled, empty))
               for u, prob in law.items())


def direct_weights(nodes):
    """Slow independent signed barycentric computation."""
    def den(u):
        v = 1
        for z in nodes:
            if u != z:
                v *= (u-z)
        return v
    return {z: Fraction(den(0), den(z)) for z in nodes}


def check_law(d, a=16, fn=channel_law):
    m, pos, neg = fn(d, a)
    direct = direct_weights(sorted(set(pos)|set(neg)))
    assert all(v == (pos.get(u, 0)-neg.get(u, 0))/pos[0]
               for u, v in direct.items())
    assert all(sum(v*u**j for u, v in direct.items()) == 0
               for j in range(d+1))
    assert sum(v*u**(d+1) for u, v in direct.items()) != 0
    assert pattern_prob(pos, m, 0, d+1) != pattern_prob(neg, m, 0, d+1)
    for empty in range(d+1):
        assert (pattern_prob(pos, m, empty, d-empty) ==
                pattern_prob(neg, m, empty, d-empty))
    return m, pos[0], pattern_prob(neg, m, 1, 0)


def states():
    x = json.loads((c.DATA/"matched_center.json").read_text())
    L, s, changed = x["side"], x["scale"], set(x["moved"])
    p = [tuple(t) for t in x["xyz"]]
    assert L*10**6 == 22448700*s and len(p) == 390
    cells = (p[:c.N], p[:c.N])
    for i, z in zip(x["moved"], p[c.N:]):
        cells[1][i] = z
    _, chains = c.labels()
    ex = c.SPEC["exchange_pairs"]
    assert ex == [[73, 25], [90, 95]]
    assert {i for pair in ex for a in pair for i in chains[a]} == changed
    return L, s, cells, changed


def bond_set(swap):
    ge, bonds = c.atom_graph(swap=swap)
    assert ge == set(range(76))
    return {(i,j,g) if i<j else (j,i,c.neg(g)) for i,j,g in bonds}


def local_stars(moved):
    adj = [c.adjacency(*c.atom_graph(swap=v)) for v in (False, True)]
    variables = {}
    for i in range(c.N):
        events = {c.ZERO} if i in moved else set()
        for a in adj:
            for j, g in a[i]:
                if j in moved:
                    events.add(g)
        assert len(events) <= 1
        if events:
            variables[i] = next(iter(events))
        else:
            assert set(adj[0][i]) == set(adj[1][i])
        for j,g in set(adj[0][i]) ^ set(adj[1][i]):
            assert i in moved or j in moved
            if i in moved and j in moved:
                assert g == c.ZERO
    return variables


@lru_cache(None)
def distances():
    """All possible near pairs, including pairs with different source cells.

    The same-slot copies with different source indices also matter. Only the
    nearest lift can ever be inside L/2. The Lipschitz displacement estimate in
    HIDDEN_TRANSITION.md protects all other images simultaneously.
    """
    L, s, cells, moved = states()
    pairs = [bond_set(v) for v in (False, True)]
    assert len(pairs[0]) == len(pairs[1]) == 456
    variables = local_stars(moved)
    gg = [0,0]
    ss = [Counter(), Counter()]
    min_sep, max_bond, min_nb = L, 0, L
    # Minimum distance to all discontinuous readout boundaries.
    guard = L
    cross = L
    checked = Counter()
    found = [set(), set()]
    for i in range(c.N):
        for j in range(i, c.N):
            variants = product(range(2) if i in moved else [0],
                               range(2) if j in moved else [0])
            for a, b in variants:
                z2, g = pg.nearest(cells[a][i], cells[b][j], L)
                reads = {}
                if i in moved:
                    reads[c.ZERO] = a
                if j in moved:
                    if g in reads and reads[g] != b:
                        # The nearest image is inconsistent, every other
                        # image at least L/2. Guard L/2 independently below.
                        assert g == c.ZERO and i in moved
                        assert z2*4 != L*L
                        guard = min(guard, abs(isqrt(z2)-L//2)-1)
                        continue
                    reads[g] = b
                if i==j and g==c.ZERO:
                    continue
                checked[len(reads)] += 1
                dist = isqrt(z2)
                guard = min(guard, abs(dist-L//2)-1)
                if len(reads) == 2:
                    cross = min(cross, dist)
                    assert dist > 766*s//100
                    continue
                # If no distinct events were read, a homogeneous template
                # already certifies this exact pair.
                same = list(set(reads.values())) or [0,1]
                inside = z2*10000 < (275*s)**2
                assert all(((i,j,g) in pairs[v]) == inside for v in same)
                min_sep = min(min_sep, dist)
                if inside:
                    max_bond = max(max_bond, dist+1)
                    for v in same:
                        found[v].add((i,j,g))
                else:
                    min_nb = min(min_nb, dist)
                if j<76 or i>=76:
                    lo, hi = (340,380) if j<76 else (289,315)
                    guard = min(guard, abs(dist-lo*s//100)-1,
                                abs(dist-hi*s//100)-1)
                    if (lo*s)**2 < 10000*z2 < (hi*s)**2:
                        for v in same:
                            if j<76:
                                gg[v] += 1
                            else:
                                ss[v][bool(reads)] += 1
    assert pairs == found and gg == [73,73]
    assert ss == [Counter({False:7, True:3})]*2
    assert min_sep > 231*s//100 and max_bond < 242*s//100
    assert min_nb > 297*s//100 and guard > 3*s//10**6
    return (len(variables), sorted(i for i in variables if i<76),
            dict(checked), gg, ss, min_sep/s, max_bond/s, min_nb/s, cross/s,
            guard/s)


def box(z, strand, h, axis=None, segment=None, m=None):
    """Closed integer boxes with hubs at offsets 0,3h,6h in a 9h cube."""
    if strand not in range(3) or h < 1 or len(z) != 3:
        raise ValueError("bad strand, width or corner")
    lo = [(9*t+3*strand)*h for t in z]
    hi = [t+h-1 for t in lo]
    if axis is not None:
        if axis not in range(3) or m is None or h % m or segment not in range(m):
            raise ValueError("bad channel data")
        width = 8*(h//m)
        lo[axis] += h+segment*width
        hi[axis] = lo[axis]+width-1
    return tuple(lo), tuple(hi)


def gap(a, b):
    return max(0, *(max(p-s, r-q) for p, q, r, s in zip(*a, *b)))


def check_layout(m=5, b=20):
    """Exhaust all distances relevant to collar collisions modulo shifts.

    An edge segment and a hub meeting it have a shared connector ID. Other
    allowed contacts are between consecutive segments of one coarse edge.
    """
    h = m*b
    def parts(z, i):
        yield (z, i, None, None), {z}, box(z, i, h)
        for axis in range(3):
            other = list(z)
            other[axis] += 1
            for j in range(m):
                ends = ({z} if j==0 else set()) | ({tuple(other)} if j==m-1 else set())
                yield (z,i,axis,j), ends, box(z,i,h,axis,j,m)
    nearest = [10*h, 10*h]
    count = 0
    origin = list(parts(c.ZERO, 0))
    # Every relative offset modulo 9h equals 0, 3h or 6h simultaneously
    # on the three axes. A cell at index +/-2 is already separated by >=3h.
    for z in product(range(-1,2), repeat=3):
        for i in range(3):
            for key, ends, part in parts(z, i):
                for k, hubs, other in origin:
                    if key == k:
                        continue
                    g = gap(part, other)
                    assert g >= 1
                    count += 1
                    if i==0 and (ends & hubs or
                                 (key[:3]==k[:3] and abs(key[3]-k[3])==1)):
                        assert g == (h+1 if key[2]==k[2] and ends & hubs else 1)
                        continue
                    nearest[int(i>0)] = min(nearest[int(i>0)], g)
                    assert g >= (min(h,8*b)+1 if i==0 else 2*h+1)
    return count, tuple(nearest)


if __name__ == "__main__":
    print("stars / cases / shells / distances (A)", distances())
    print("box checks, smallest excluded separations", check_layout())
    print("d m Pr_Z0(+) Pr_vacancy(both)")
    for d in (2,3,4,8,16,32,64):
        m, value, miss = check_law(d)
        print(d, m, format(float(value),".10f"), format(float(miss),".10f"))
    print("extra-node d m Pr_Z0(+) Pr_vacancy(both) E_Z")
    for d in (2,3,4,8,16,32,64):
        m, value, miss = check_law(d, 64, sparse_law)
        print(d, m, *(format(float(v),".10f") for v in (value,miss,m*miss)))
