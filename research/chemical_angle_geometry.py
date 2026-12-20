"""Rigorous shared-angle certificate for all 13 Ge-Se cell variants.

All acceptance tests use integers or rational arithmetic.
The approximate matrix B is constructed numerically for convenience, then
rounded and tested from scratch with integers; a failed test aborts.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, degrees, prod, sqrt
from pathlib import Path
import json

if __package__:
    from . import chemical_decorated_geometry as d
else:
    import chemical_decorated_geometry as d

SPEC = Path(__file__).with_name('data')/'chemical_angle_geometry.json'
H = d.UNIT
K = 10**7
ZERO = d.ZERO


def canonical(a):
    if len(a) == 4 and a[0] in 'DRU' and a[1] == '0':
        if a[3] == '0':
            return a[0]+'-first'
        if int(a[3]) == int(a[2])-1:
            return a[0]+'-last'
    return a


def load():
    raw = json.loads(SPEC.read_text())
    assert raw['unit'] == '1e-8 angstrom'
    T = tuple(map(tuple, raw['T']))
    P = {a: tuple(x) for a, x in raw['positions'].items()}
    assert len(T) == 3 and len(P) == 85
    assert all(len(v) == 3 and all(type(x) is int for x in v)
               for v in T+tuple(P.values()))
    assert set(P) == set().union(*(d.slot_names(s) for s in d.STATES))
    assert T == d.load('common_scan')[0]
    assert all(d.dot(t, t) < (10*H)**2 for t in T)
    X = {canonical(a): x for a, x in P.items()}
    assert all(X[canonical(a)] == x for a, x in P.items())
    assert len(X) == 71
    return T, P

def classes(state):
    """The two boundary pairs and the common middle class in order."""
    m, j = state[0], int(state[1])
    assert state in d.STATES and m in 'DRU'
    return (m+'-left', m+'-second')+('middle',)*(j-4)+(m+'-penult', m+'-right')


def chords():
    groups = defaultdict(list)
    for state in d.STATES:
        if state[0] not in 'DRU':
            continue
        path, gain = next(d.paths(state))
        assert gain == ZERO and len(path) == int(state[1])+2
        for key, a, b in zip(classes(state), path, path[2:]):
            groups[key].append((canonical(a), canonical(b), ZERO))
    assert len(groups) == 13 and sum(map(len, groups.values())) == 53
    return groups


def equations(T, P):
    """Return 2 H^2 F and H J on the 213 shared coordinates."""
    X = {canonical(a): x for a, x in P.items()}
    assert len(X) == 71 and all(X[canonical(a)] == x for a, x in P.items())
    pos = {a: 3*i for i, a in enumerate(sorted(X))}
    def value(key):
        a, b, g = key
        assert a != b and sum(map(abs, g)) <= 1
        v = d.sub(d.add(X[b], d.move(T, g)), X[a])
        grad = {pos[b]+i: q for i, q in enumerate(v)}
        grad.update({pos[a]+i: -q for i, q in enumerate(v)})
        return d.dot(v, v), grad
    _, targets = d.topology(P)
    bonds = {}
    for (a, b, g), r in sorted(targets.items()):
        key = canonical(a), canonical(b), g
        if key in bonds:
            assert bonds[key] == r
        bonds[key] = r
    assert len(bonds) == 92
    f, J = [], []
    for key, r in sorted(bonds.items()):
        z, row = value(key)
        f.append(z-r*r)
        J.append(row)
    for key, pairs in sorted(chords().items()):
        z0, row0 = value(pairs[0])
        for pair in pairs[1:]:
            z, row = value(pair)
            f.append(z-z0)
            J.append({i: row.get(i, 0)-row0.get(i, 0)
                      for i in sorted(set(row) | set(row0))})
    assert len(f) == len(J) == 132
    return f, J


def candidate(J):
    """Obtain a candidate K B by Gauss-Jordan on J J^T. Not trusted."""
    n = len(J)
    G = [[sum(a*v.get(k, 0) for k, a in u.items())/(H*H) for v in J]
         + [float(i == j) for j in range(n)] for i, u in enumerate(J)]
    for i in range(n):
        pivot = G[i][i]
        row = G[i] = [t/pivot for t in G[i]]
        for j in range(n):
            if j != i:
                t = G[j][i]
                G[j] = [u-t*v for u, v in zip(G[j], row)]
    cols = [[] for _ in range(213)]
    for j, row in enumerate(J):
        for k, v in row.items():
            cols[k].append((j, v/H))
    return [[round(K*sum(v*G[j][n+i] for j, v in col)) for i in range(n)]
            for col in cols]


def check_inverse(J, B):
    n = len(J)
    assert n == 132 and len(B) == 213
    assert all(len(row) == n and all(type(b) is int for b in row) for row in B)
    norm = max(sum(map(abs, row)) for row in B)
    assert norm < 5*K
    err = 0
    for i, row in enumerate(J):
        err = max(err, sum(abs((H*K if i == j else 0) -
                               sum(v*B[k][j] for k, v in row.items()))
                           for j in range(n)))
    assert 1000*err < H*K
    return F(norm, K), F(err, H*K)

def check_ift(T, P):
    f, J = equations(T, P)
    norm, err = check_inverse(J, candidate(J))
    residual = F(max(map(abs, f)), 2*H**2)
    assert residual < F(2, 10**7)
    v = F(d.det3(*T), H**3)
    e = F(1, 10**10)
    assert (1-e)**3 < F(45, 4)/(d.RHO*v) < (1+e)**3
    # Changing T to the exact-density basis moves each row by < 10^-9.
    r = F(3, 10**7)
    lip = err+(24*norm*r+F(6, 10**9))*norm
    assert lip < F(1, 500)
    assert residual+F(3, 10**9)+lip*r < r
    assert 3*(norm*r)**2 < F(3, 10**6)**2
    return residual, norm, err


def check_pairs(T, P):
    owners, bonds = d.topology(P)
    for i in range(3):
        c = d.cross(T[i-2], T[i-1])
        proj = [d.dot(c, x) for x in P.values()]
        gap = 2*d.det3(*T)-(max(proj)-min(proj))
        assert gap > 0 and (100*gap)**2 > (387*H)**2*d.dot(c, c)
    names = sorted(P)
    shortest = mobile = (6*H)**2
    seen, ge_pairs, count = set(), set(), 0
    for g in product((-1, 0, 1), repeat=3):
        t = d.move(T, g)
        for i, a in enumerate(names):
            for b in names[i:]:
                if a == b and g <= ZERO:
                    continue
                if g == ZERO and not owners[a] & owners[b]:
                    continue
                q = d.sub(d.add(P[b], t), P[a])
                r = d.dot(q, q)
                count += 1
                if d.ge(a) and d.ge(b):
                    if 10**4*r < (386*H)**2:
                        ge_pairs.add((a, b, g))
                    else:
                        assert 10**4*r > (387*H)**2
                if (d.mobile(a) and d.ge(b)) or (d.mobile(b) and d.ge(a)):
                    mobile = min(mobile, r)
                if 16*r < (11*H)**2:
                    key = a, b, g
                    assert key in bonds
                    target = bonds[key]
                    assert (target-3)**2 < r < (target+3)**2
                    seen.add(key)
                else:
                    shortest = min(shortest, r)
    assert ge_pairs == {('B', 'DA1', (1, 0, 0)), ('DA0', 'DA1', ZERO)}
    assert count == 94532 and seen == set(bonds)
    assert 10**6*shortest > (2814*H)**2
    assert 10**6*mobile > (3219*H)**2
    return shortest, mobile


def check_angle(u, v):
    a, b = d.dot(u, v), d.dot(u, u)*d.dot(v, v)
    assert b > 0 and (100*a)**2 < (23 if a >= 0 else 80)**2*b
    return degrees(acos(a/sqrt(b)))


def check_geometry(T, P):
    ge, se = [], []
    for star, _ in d.ge_stars(T, P):
        co = [(-1)**i*d.det3(*(star[:i]+star[i+1:])) for i in range(4)]
        assert all(t*co[0] > 0 for t in co)
        assert 100*min(map(abs, co)) > 7*abs(sum(co))
        for tri in combinations(star, 3):
            assert (100*d.det3(*tri))**2 > 18**2*prod(d.dot(x, x) for x in tri)
        ge.extend(check_angle(a, b) for a, b in combinations(star, 2))
    assert len(ge) == 846*6
    p = P['DA0']
    w = abs(d.det3(*(d.sub(P[name], p) for name in ('DA1', 'DS0', 'DS1'))))
    assert w > 5*H**3
    variants = {pair for state in d.STATES for pair in d.paths(state)}
    assert len(variants) == 27
    for names, end in sorted(variants):
        x = [P[name] for name in names]
        x[-1] = d.add(x[-1], d.move(T, end))
        se.extend(check_angle(d.sub(a, b), d.sub(c, b))
                  for a, b, c in zip(x, x[1:], x[2:]))
        rows = []
        for a, b in zip(x, x[1:]):
            p, v = d.sub(a, x[0]), d.sub(b, a)
            assert d.dot(p, p) < (6*H)**2
            assert 10**6*d.dot(v, v) < (2371*H)**2
            rows.append(d.mul(237*H//100, v)+d.cross(p, v))
        matrix = d.gram(list(zip(*rows)) if len(rows) > 6 else rows)
        bound = (237*H//100)*(2371*H//1000)
        G = [[10000*q-int(i == j)*(14*bound)**2 for j, q in enumerate(row)]
             for i, row in enumerate(matrix)]
        assert d.pd(G) > 0
    return (min(ge), max(ge)), (min(se), max(se))


def verify():
    T, P = load()
    shortest, mobile = check_pairs(T, P)
    ge, se = check_geometry(T, P)
    residual, norm, err = check_ift(T, P)
    return dict(nonbond=sqrt(shortest)/H, ge_to_mobile=sqrt(mobile)/H,
                Ge=ge, Se=se, residual=float(residual), norm=float(norm),
                inverse_error=float(err))


if __name__ == '__main__':
    print(verify())
