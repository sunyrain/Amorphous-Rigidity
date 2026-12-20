"""Exact integer certificate for the decorated Ge-Se diamond networks.

Each slot belongs to a subset of the thirteen legal cell states.  No correlation
between distinct cells is needed to obtain the geometry bounds.  Floating
point is used only for the printed summary, never for a certificate test.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, degrees, prod, sqrt
from pathlib import Path
import json

if __package__:
    from .chemical_mixed_geometry import (
        add, sub, mul, dot, cross, det3, pd, move, shift, ZERO, UNIT)
else:
    from chemical_mixed_geometry import (
        add, sub, mul, dot, cross, det3, pd, move, shift, ZERO, UNIT)

SPEC = Path(__file__).with_name('data')/'chemical_decorated_geometry.json'
COMMON = SPEC.with_name('chemical_decorated_common.json')
CASES = ('balanced', 'scan', 'common_balanced', 'common_scan')
RHO = F('0.03359')
SIZES = dict(balanced=F(7500, 653), scan=F(45, 4))
STATES = {f'{m}{n}': (n, l, 1, 1)
          for m, lengths, l in (('D', (4, 5, 6, 7), 1), ('R', (4, 5, 6, 7), 1),
                                ('T', (2, 3, 4), 3), ('U', (4, 5), 2))
          for n in lengths}


def load(case):
    assert case in CASES
    raw = json.loads((COMMON if case.startswith('common_') else SPEC).read_text())
    assert raw['unit'] == '1e-8 angstrom'
    T = tuple(map(tuple, raw[case]['T']))
    P = {a: tuple(p) for a, p in raw[case]['positions'].items()}
    assert len(T) == 3 and len(P) == 85
    assert all(len(v) == 3 and all(type(x) is int for x in v)
               for v in T+tuple(P.values()))
    return T, P


def start(m, i):
    return 'DA'+str(int(i not in (0, 3))) if m == 'D' else m+'A'


def paths(state):
    """Ordered slot names and gain of the *last* link for each path."""
    m = state[0]
    for i, l in enumerate(STATES[state]):
        yield ((start(m, i),) + tuple(f'{m}{i}{l}{j}' for j in range(l))
               + ('B',)), mul(-1, shift(i))
    if m == 'D':
        for j in (0, 1):
            yield ('DA0', 'DS'+str(j), 'DA1'), ZERO


def slot_names(state):
    return frozenset(a for names, _ in paths(state) for a in names)


def ge(a):
    return a == 'B' or a[1] == 'A'


def topology(P):
    owners = {a: set() for a in P}
    bonds = {}
    for state in STATES:
        for names, end in paths(state):
            for a in names:
                owners[a].add(state)
            for a, b in zip(names, names[1:]):
                z = end if b == names[-1] else ZERO
                assert a != b and not (ge(a) and ge(b))
                key = (a, b, z) if a < b else (b, a, mul(-1, z))
                bonds[key] = (237 if ge(a) or ge(b) else 235)*UNIT//100
    assert len(bonds) == 106 and all(owners.values())
    return owners, bonds


def mobile(a):
    return (len(a) == 4 and a[0] in 'DRU' and a[1] == '0'
            and 0 < int(a[3]) < int(a[2])-1)


def check_pairs(T, P, common=False):
    owners, expected = topology(P)
    volume = det3(*T)
    for i in range(3):
        c = cross(T[i-2], T[i-1])
        values = [dot(p, c) for p in P.values()]
        gap = 2*volume-(max(values)-min(values))
        assert gap > 0 and (100*gap)**2 > (353*UNIT)**2*dot(c, c)
    labels = sorted(P)
    nearest = primary = ge_to_mobile = ge_other = (5*UNIT)**2
    direct = set()
    count = 0
    for z in product((-1, 0, 1), repeat=3):
        t = move(T, z)
        for i, a in enumerate(labels):
            for b in labels[i:]:
                if a == b and z <= ZERO:
                    continue
                if z == ZERO and not owners[a] & owners[b]:
                    continue
                q = sub(add(P[b], t), P[a])
                rr = dot(q, q)
                count += 1
                if 16*rr < (11*UNIT)**2:
                    key = (a, b, z)
                    assert key in expected
                    direct.add(key)
                    r = expected[key]
                    assert (r-2)**2 < rr < (r+2)**2
                else:
                    nearest = min(nearest, rr)
                    if ge(a) or ge(b):
                        ge_other = min(ge_other, rr)
                        if mobile(a) or mobile(b):
                            ge_to_mobile = min(ge_to_mobile, rr)
                    if not (a.startswith('D07') or b.startswith('D07')):
                        primary = min(primary, rr)
    assert direct == set(expected)
    assert (1000**2)*nearest > (2883*UNIT)**2
    if common:
        assert (1000**2)*nearest > (2929*UNIT)**2
        assert (1000**2)*ge_other > (3029*UNIT)**2
        assert (1000**2)*ge_to_mobile > (3219*UNIT)**2
    else:
        assert (1000**2)*primary > (2939*UNIT)**2
    return count, nearest, primary, ge_to_mobile

def angle(a, b, extra=False):
    s, r = dot(a, b), dot(a, a)*dot(b, b)
    low, high = (75, 15) if extra else (69, 14)
    assert r > 0 and 10**4*s*s < (high if s >= 0 else low)**2*r
    return degrees(acos(s/sqrt(r)))


def ge_stars(T, P):
    """All A stars are local.  B may see four unrelated cell states."""
    terminals = [set() for _ in range(4)]
    local = set()
    for state in STATES:
        adj = {}
        for names, gain in paths(state):
            adj.setdefault(names[0], set()).add(names[1])
            if names[-1] == 'B':
                i = int(names[-2][1])
                assert gain == mul(-1, shift(i))
                terminals[i].add(names[-2])
            else:
                adj.setdefault(names[-1], set()).add(names[-2])
        for center, arms in adj.items():
            assert len(arms) == 4
            local.add((center, tuple(sorted(arms))))
    assert len(local) == 14 and list(map(len, terminals)) == [13, 4, 4, 4]
    for center, arms in sorted(local):
        yield tuple(sub(P[a], P[center]) for a in arms), any(a.startswith('D07') for a in arms)
    for choice in product(*map(sorted, terminals)):
        yield tuple(sub(add(P[a], move(T, shift(i))), P['B'])
                    for i, a in enumerate(choice)), choice[0].startswith('D07')


def check_stars(T, P, common=False):
    ge_angles = []
    count = 0
    for V, extra in ge_stars(T, P):
        cof = [(-1)**j*det3(*(V[:j]+V[j+1:])) for j in range(4)]
        assert all(s*cof[0] > 0 for s in cof)
        assert 100*min(map(abs, cof)) > (5 if common else 8)*abs(sum(cof))
        for tri in combinations(V, 3):
            assert (100*det3(*tri))**2 > (12 if common else 20)**2*prod(dot(v, v) for v in tri)
        ge_angles.extend(angle(x, y, extra or common) for x, y in combinations(V, 2))
        count += 1
    assert count == 846
    p = P['DA0']
    w = abs(det3(*(sub(P[a], p) for a in ('DA1', 'DS0', 'DS1'))))
    assert 2*w > (4 if common else 7)*UNIT**3
    return ge_angles, w


def gram(rows):
    return [[dot(a, b) for a in rows] for b in rows]


def check_axis(rows, common=False):
    # Divide all integer rows by the same upper bound on |d|*2.37.
    # Row-wise normalization only increases the nonzero singular values.
    if len(rows) > 6:
        rows = list(zip(*rows))
    H = gram(rows)
    bound = (UNIT*237//100)*(UNIT*2371//1000)
    G = [[10000*q-int(i == j)*((16 if common else 18)*bound)**2 for j, q in enumerate(row)]
         for i, row in enumerate(H)]
    assert pd(G) > 0


def check_paths(T, P, common=False):
    choices = set(pair for state in STATES for pair in paths(state))
    assert len(choices) == 27
    se_angles = []
    for names, gain in sorted(choices):
        x = [P[a] for a in names]
        x[-1] = add(x[-1], move(T, gain))
        shared = common and names[1][0] in 'DRU' and names[1][1] == '0'
        d = sub(x[-2], x[-4]) if shared else sub(x[-1], x[-3])
        assert (310*UNIT)**2 < 10000*dot(d, d) < (440*UNIT)**2
        rows = []
        for a, b in zip(x, x[1:]):
            p, d = sub(a, x[0]), sub(b, a)
            assert 100*dot(p, p) < (65*UNIT)**2
            assert 10**6*dot(d, d) < (2371*UNIT)**2
            rows.append(mul(237*UNIT//100, d)+cross(p, d))
        check_axis(rows, common)
        se_angles.extend(angle(sub(a, b), sub(c, b), common or names[1].startswith('D07'))
                         for a, b, c in zip(x, x[1:], x[2:]))
    return se_angles


def composition(counts):
    """A,B,C,q,U,phi per Se, plus the exact species counts and x."""
    g = s = shared = A = B = C = U = 0
    for state, weight in counts.items():
        weight = F(weight)
        assert weight >= 0
        g += weight*(2+int(state.startswith('D')))
        shared += 2*weight*int(state.startswith('D'))
        for names, _ in paths(state):
            l = len(names)-2
            s += weight*l
            A += weight*max(0, l-4)
            B += 2*weight*int(l >= 4)
            C += weight*int(l == 3)
            U += weight*max(0, l-5)
    return dict(Ge=g, Se=s, x=g/(s+g), A=A/s, B=B/s, C=C/s,
                q=(A+B+C)/s, U=U/s, phi=shared/s)

def verify(case):
    T, P = load(case)
    common = case.startswith('common_')
    if common:
        for m in 'DRU':
            ends = {(P[names[1]], P[names[-2]]) for state in STATES
                    if state[0] == m for names, _ in paths(state)
                    if names[1][1] == '0'}
            assert len(ends) == 1
    pairs, nearest, primary, shell = check_pairs(T, P, common)
    ge_angles, w = check_stars(T, P, common)
    se_angles = check_paths(T, P, common)
    vol = F(det3(*T), UNIT**3)
    rho = SIZES[case.split('_')[-1]]/vol
    assert abs(rho-RHO) < F(1, 10**10)
    def diag(prefix):
        v = sub(P[prefix+'0'], P[prefix+'1'])
        return sqrt(dot(v, v))/UNIT
    return dict(pairs=pairs, volume=float(vol), rho=float(rho),
                nonbond=sqrt(nearest)/UNIT, ge_to_mobile=sqrt(shell)/UNIT, without_D7=sqrt(primary)/UNIT,
                Ge=(min(ge_angles), max(ge_angles)),
                Se=(min(se_angles), max(se_angles)),
                GeGe=diag('DA'), SeSe=diag('DS'), tetra6=w/UNIT**3)


if __name__ == '__main__':
    for label in CASES:
        print(label, verify(label))
    print('653', composition(dict(D6=194, R6=194, T3=265)))
    print('1000', composition(dict(D6=250, R6=250, R5=123, T3=127, U4=250)))
