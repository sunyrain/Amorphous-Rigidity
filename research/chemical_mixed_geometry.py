"""Exact local checks for a diamond Ge graph with mixed Se path lengths.

Floating-point results are only used for display. All pass/fail checks
use integers or fractions, including the conservative volume obstruction.
"""
from csv import DictReader
from fractions import Fraction as F
from itertools import combinations, product
from hashlib import sha256
from math import acos, degrees, factorial, isqrt, prod, sqrt
from pathlib import Path
import json

SPEC = Path(__file__).with_name('data')/'chemical_mixed_geometry.json'
UNIT = 100_000_000
ZERO = (0, 0, 0)
LENGTHS = ((2, 3, 4, 5), (1, 3), (1,), (1,))
KEYS = tuple((i, n) for i, lengths in enumerate(LENGTHS) for n in lengths)
CASES = ('independent', 'lines', 'equal')


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def mul(a, x):
    return tuple(a*b for b in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


def det3(a, b, c):
    return dot(a, cross(b, c))


def pd(matrix):
    """Positive determinant by fraction-free elimination, or 0 if not PD."""
    a = [row[:] for row in matrix]
    h = 1
    for i in range(len(a)):
        if a[i][i] <= 0:
            return 0
        for j in range(i+1, len(a)):
            for k in range(i+1, len(a)):
                u = a[i][i]*a[j][k]-a[i][k]*a[j][i]
                assert u % h == 0
                a[j][k] = u//h
        h = a[i][i]
    return h


def load(label='independent'):
    assert label in CASES
    data = json.loads(SPEC.read_text())
    assert data['unit'] == '1e-8 angstrom'
    q = data[label]
    D = tuple(map(tuple, q['D']))
    T = tuple(sub(D[0], x) for x in D[1:])
    P = {(i, n): tuple(map(tuple, q['paths'][f'{i}_{n}'])) for i, n in KEYS}
    assert len(D) == 4
    assert all(len(v) == 3 and all(type(x) is int for x in v)
               for v in D+sum(P.values(), ()))
    assert all(len(row) == n for (i, n), row in P.items())
    return D, T, P


def shift(d):
    return tuple(int(d == i) for i in range(1, 4))


def move(T, z):
    return tuple(dot(z, col) for col in zip(*T))


def line(d, n):
    if d == 0:
        return 0 if n == 5 else 2
    if d == 1:
        return 0 if n == 1 else 2
    return None


def coexist(label, a, b, z):
    """a in cell 0 and b in cell z.  None denotes either Ge site."""
    if a is None or b is None:
        return True
    if not any(z) and a[0] == b[0] and a != b:
        return False
    if label == 'lines' and z[1:] == (0, 0) and max(a[0], b[0]) < 2:
        return line(*a) == line(*b)
    return True


def check_pairs(label, D, T, P):
    v = det3(*T)
    coords = [ZERO, D[0]]
    owner = [None, None]
    intended = set()
    for (d, n), row in P.items():
        first = len(coords)
        coords.extend(row)
        owner.extend([(d, n)]*n)
        intended.add((0, first, ZERO))
        intended.add((1, first+n-1, shift(d)))
        intended.update((j, j+1, ZERO) for j in range(first, first+n-1))
    assert len(intended) == 28 and len(coords) == 22
    # For any translation z with |z_i| >= 2, project on the i-th cofactor.
    # Every such separation is > 4.9 angstrom, including copies of a site.
    for i in range(3):
        a = cross(T[i-2], T[i-1])
        y = [dot(x, a) for x in coords]
        gap = 2*v-(max(y)-min(y))
        assert gap > 0 and 100*gap**2 > (49*UNIT)**2*dot(a, a)
    direct = set()
    nearest = (5*UNIT)**2
    ge_nearest = (5*UNIT)**2
    count = 0
    for z in product((-1, 0, 1), repeat=3):
        t = move(T, z)
        for i, x in enumerate(coords):
            for j in range(i, len(coords)):
                if i == j and z <= ZERO:
                    continue
                if not coexist(label, owner[i], owner[j], z):
                    continue
                q = sub(add(coords[j], t), x)
                r = dot(q, q)
                assert r > 0
                count += 1
                if j < 2:
                    ge_nearest = min(ge_nearest, r)
                if 16*r < (11*UNIT)**2:
                    direct.add((i, j, z))
                else:
                    nearest = min(nearest, r)
    assert direct == intended
    lower = dict(independent=31799, lines=31699, equal=31599)[label]
    assert nearest*10**8 > (lower*UNIT)**2
    assert ge_nearest > (4*UNIT)**2
    return count, nearest, ge_nearest


def angle(x, y, cap=F(3, 5)):
    t = dot(x, y)
    n = dot(x, x)*dot(y, y)
    assert t < 0 and 10**6*t*t > 9*n
    assert t*t < cap*cap*n
    return degrees(acos(t/sqrt(n)))


def star(arms, equal=False):
    # Cramer's rule for the barycentric weights of the origin.
    cofs = [(-1)**i*det3(*(arms[:i]+arms[i+1:])) for i in range(4)]
    assert all(v*cofs[0] > 0 for v in cofs)
    assert 100*min(map(abs, cofs)) > (3 if equal else 10)*abs(sum(cofs))
    for tri in combinations(arms, 3):
        assert (100*det3(*tri))**2 > (8 if equal else 34)**2*prod(dot(x, x) for x in tri)
    return [angle(x, y) for x, y in combinations(arms, 2)]


def chain(path, lower):
    """Axis rows (u,p cross u / 2.37A), u the unit bond direction."""
    g = 237*UNIT
    axes, norm2, lengths = [], [], []
    for p, q in zip(path, path[1:]):
        d = sub(q, p)
        s = dot(d, d)
        assert (23089*UNIT)**2 < 10**8*s < (24111*UNIT)**2
        assert dot(p, p) < (7*UNIT)**2
        axes.append(mul(g, d)+mul(100, cross(p, d)))
        norm2.append(g*g*s)
        lengths.append(s)
    gram = [[lower.denominator**2*dot(x, y)
             - (lower.numerator**2*norm2[i] if i == j else 0)
             for j, y in enumerate(axes)] for i, x in enumerate(axes)]
    assert pd(gram)
    return lengths


def means(squares):
    """Endpoints of the composition-compatible line mixtures.

    The first vector in 125 cells has 28 length-three paths in direction 0.
    The second has 14 of length two and 14 of length four instead.
    """
    results = []
    for frequencies in [(0, 28, 0, 97, 97, 28, 125, 125),
                        (14, 0, 14, 97, 97, 28, 125, 125)]:
        endpoints, inner = [], []
        for key, m in zip(KEYS, frequencies):
            r = squares[key]
            endpoints.extend([r[0], r[-1]]*m)
            inner.extend(r[1:-1]*m)
        assert (len(endpoints), len(inner)) == (1000, 500)
        pair = []
        for lst, target in [(endpoints, 237), (inner, 235)]:
            lower = sum(isqrt(d*10**8) for d in lst)
            approx = F(lower, UNIT*10**4*len(lst))
            assert abs(approx-F(target, 100))+F(1, UNIT*10**4) < F(3, 10**9)
            pair.append(float(approx))
        results.append(pair)
    return results


def verify(label='independent'):
    D, T, P = load(label)
    volume = F(det3(*T), UNIT**3)
    assert abs(10/volume-F(3359, 100000)) < F(1, 10**10)
    count, nearest, ge_nearest = check_pairs(label, D, T, P)
    se, ge, squares = [], [], {}
    independent = label != 'lines'
    lower = F(dict(independent=32, lines=15, equal=27)[label], 100)
    for (d, n), row in P.items():
        path = (ZERO,)+row+(D[d],)
        squares[d, n] = chain(path, lower)
        if label == 'equal':
            for j, s in enumerate(squares[d, n]):
                target = (237 if j in (0, n) else 235)*UNIT//100
                assert (target-1)**2 < s < (target+1)**2
            t = sub(path[-3], path[-1])
            assert (33*UNIT)**2 < 100*dot(t, t) < (43*UNIT)**2
        se.extend(angle(sub(x, y), sub(z, y), F(3, 5) if independent else F(1, 2))
                  for x, y, z in zip(path, path[1:], path[2:]))
    for v in product(*LENGTHS):
        keys = list(enumerate(v))
        if not coexist(label, keys[0], keys[1], ZERO):
            continue
        ge.extend(star([P[k][0] for k in keys], label == 'equal'))
        ge.extend(star([sub(P[k][-1], D[k[0]]) for k in keys], label == 'equal'))
    assert len(se) == 20 and len(ge) == (96 if independent else 48)
    lengths = [sqrt(r)/UNIT for row in squares.values() for r in row]
    return dict(volume=float(volume), density=float(10/volume), pairs=count,
                bond=(min(lengths), max(lengths)), nonbond=sqrt(nearest)/UNIT,
                GeGe=sqrt(ge_nearest)/UNIT,
                Se=(min(se), max(se)), Ge=(min(ge), max(ge)),
                sigma_lower=float(lower), means=means(squares))


def obstruction():
    """Rational checks for the bounds in CHEMICAL_MIXED_GEOMETRY.md."""
    length = F(243, 100)
    window = F(38, 10)
    v0 = 10/F(3362, 100000)
    a2, r2 = F(37, 5)*length**2, F(16, 5)*length**2
    a, r = F(6611, 1000), F(4347, 1000)
    assert a*a > a2 and r*r > r2
    t, s = F(9, 20), F(4813, 100)
    assert (3+t)*(t*a2+s)**3 < 27*t*v0**2
    # A slightly weaker bound extends to x_Ge up to 0.2005.
    v1 = 2/(F(3362, 100000)*F(2005, 10000))
    assert (3+t)*(t*a2+F(4801, 100))**3 < 27*t*v1**2
    assert 2*window**2+r2 < s
    # Any nonzero same-sublattice translation is outside the window.
    assert window*(2*a*r+r2) < v0
    # An opposite-sublattice vector inside has barycentric m0=0.
    assert 256*r2**3 < 27*v0**2
    # None of its other integer coefficients can have magnitude >= 2.
    assert 27*(r2*(a+r))**2 < (4*v0)**2
    # The remaining nontrivial case is a parallelogram.
    assert 2*(a*r2+r2*r2/(4*a)) < v0
    # Large-cell lower bounds for the k=0 fraction 97/125.
    discard = F(28, 125)
    fraction = ((s-3*window**2)/(r2-window**2)-discard)/(3-discard)
    assert fraction > F(308, 1000)
    assert F(43469, 10000)**2 < r2 and F(3215, 1000)**2 < s-2*r2
    mean = (2*F(43469, 10000)+F(3215, 1000)-discard*r)/(3-discard)
    assert mean > F(3939, 1000)
    return float(fraction), float(mean)


def check_minorant():
    """Exact lower bound for sinc^4(3*(r-4.25)) on [0,4.347]."""
    slope, offset = F(156, 1000), F(2004, 1000)
    assert slope*F(358, 100)**2 < offset
    # On each interval bound the sinc term at the more distant endpoint,
    # and the increasing quadratic at the right endpoint.
    for j in range(35800, 43470):
        t = F(3*max(abs(j-42500), abs(j+1-42500)), 10000)
        assert t <= F(201, 100)
        sinc = sum((-t*t)**m/factorial(2*m+1) for m in range(6))
        assert sinc > 0 and sinc**4 > slope*F(j+1, 10000)**2-offset
    return slope*F(4813, 100)-3*offset, slope*F(4801, 100)-3*offset


def neutron(ring=False):
    """Outward bounds from decimal Ge-Ge partials. Ring uses a lower bound."""
    path = SPEC.with_name('bath_00638.csv')
    assert sha256(path.read_bytes()).hexdigest() == (
        'a0402d8f4b44377139647ced1ad8a865ca9e4bc3090e73d679d54398cbadbd0e')
    with path.open() as fp:
        rows = [tuple(F(d[k]) for k in ('r_A_or_q_invA', 'value', 'reported_error'))
                for d in DictReader(fp) if d['series'] == 'S4_GeGe']
    assert len(rows) == 464
    assert all(k == F(n, 20) and s >= 0 for n, (k, v, s) in enumerate(rows, 7))

    def atan_inv(x, n):
        return sum(F((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(n))

    p = F('3.141592653589793')
    eps = F('1e-15')
    assert p < 16*atan_inv(5, 16)-4*atan_inv(239, 17)
    assert p+eps > 16*atan_inv(5, 17)-4*atan_inv(239, 16)
    assert F('3.142')**31/factorial(31) < eps
    if ring:
        x, rho, A, r = F(1, 5), F('.03356'), F(5, 2), F(21, 4)
    else:
        x, rho, A, r = F(1, 5), F('.03359'), F(3), F(17, 4)
    baseline = 4*(p if ring else p+eps)**2*x*rho/A*(2*r*r/3+1/(2*A*A))
    assert ring or baseline < F('1.07')
    total, absolute, missing = baseline, F(0), F(0)
    for n in range(1, int(80*A)+1):  # k >= 4A has zero weight
        k = F(n, 20)
        j = round(k*r/(2*p))
        y = k*r-2*j*p
        assert abs(y) <= p and 0 <= j <= 8
        sn = sum((-1)**m*y**(2*m+1)/factorial(2*m+1) for m in range(15))
        cs = sum((-1)**m*y**(2*m)/factorial(2*m) for m in range(16))
        t = k/(2*A)
        if t < 1:
            b, d = F(2, 3)-t*t+t**3/2, -2*t+3*t*t/2
        else:
            b, d = (2-t)**3/6, -(2-t)**2/2
        factor = -x*k/(10*A)
        w = factor*(-r*b*sn+d*cs/(2*A))
        err = abs(factor)*(r*abs(b)+abs(d)/(2*A))*17*eps
        if n < 7:
            missing += abs(w)+err
        else:
            _, v, e = rows[n-7]
            total += w*(v-1)+(-1 if ring else 1)*err*abs(v-1)
            absolute += (abs(w)+err)*e
    # Alias factors cut at half the sampling period.
    M = 40*p
    if ring:
        assert total > F('1.44140') and absolute < F('.44983') and missing < F('.02473')
        assert 40*M/(A**4*(M-2*r)**4) < F('.000000732')
        assert F('5.75')*(1+(A*r)**(-4)) < F('5.751')
        assert 2*F('5.75')/(A**4*(F('5.75')-r)**4) < F('5.751')
    else:
        assert total < F('.52047') and absolute < F('.41338') and missing < F('.01506')
        assert 40*M/(A**4*(M-2*r)**4) < F('.00000033')
        assert 5*(1+(A*r)**(-4)) < F('5.001')
        assert 2*5/(A**4*(5-r)**4) < 5
    return float(total), float(absolute), float(missing)


def upper(H=5, B0=10**6, B1=F(1, 2), scale=1):
    """Conditional bound for the homogeneous glass, not the periodic lattice."""
    assert min(H, B0, B1, scale) >= 0
    data = F('.52047')+F('1.07')*F(3, 3359)+F('.41338')*scale+F('.01506')*H
    alias = 4*F('3.142')*F('.03362')*F('.2005')*(F('.00000033')*B0+F('5.001')*B1)
    return F(2005, 2000)*data+alias


def ring_lower(H=5, B0=10**6, B1=F(1, 2), scale=1):
    """Lower bound for the homogeneous glass in the 5.25 angstrom kernel."""
    assert min(H, B0, B1, scale) >= 0
    data = F('1.44140')-F('.44983')*scale-F('.02473')*H
    alias = 4*F('3.142')*F('.03362')*F('.2005')*(F('.000000732')*B0+F('5.751')*B1)
    return F(1995 if data >= 0 else 2005, 2000)*data-alias


def ring_upper(delta=F('.15')):
    """Upper bound allowing arbitrary Ge registry choices, plus bounded
    changes delta in near pair distances.  All other pairs use packing.
    """
    assert 0 <= delta <= F('.15')
    path = SPEC.with_name('chemical_ring_geometry.json')
    assert sha256(path.read_bytes()).hexdigest() == (
        '600ea8ac6470fef20901ece5953d38994568a02ae418eef05df8330d4702bd9a')
    data = json.loads(path.read_text())
    u = data['unit_A_denominator']
    assert u == 10**9
    D = [(tuple(p),) for p in data['sites'][:12]]
    assert not any(int(i) < 12 for i in data['s_replacements'])
    for i, p in data['g_replacements'].items():
        if int(i) < 12:
            D[int(i)] += (tuple(p),)
    assert len(D) == 12 and [len(v) for v in D] == [2]+[1]*11
    T = tuple(map(tuple, data['lattice_rows']))
    A, r0, R, d = F(5, 2), F(21, 4), F(15), F(17, 10)
    for i in range(3):
        a = cross(T[i-2], T[i-1])
        y = [dot(x, a) for v in D for x in v]
        gap = 5*det3(*T)-(max(y)-min(y))
        assert gap > 0 and gap**2 > ((R+delta)*u)**2*dot(a, a)

    def envelope(s):
        assert s > ((2*d+delta)*u)**2
        if s >= ((R+delta)*u)**2:
            return 0
        # For r in this uncertainty band, t <= A|r-r0|.
        x = F(isqrt(s), u)
        t = A*max(0, abs(x-r0)-delta-F(1, u))
        if t <= 3:
            sinc = sum((-t*t)**j/factorial(2*j+1) for j in range(7))
            h = max(sinc, F(1, 4))
        else:
            h = min(F(1, 4), 1/t)
        w = h**4+(A*(x-delta+r0))**(-4)
        return 1+(u*w.numerator)//w.denominator

    total = 0
    for z in product(range(-4, 5), repeat=3):
        if z[2] % 2 or (z[0]-z[1]-z[2]//2) % 3:
            continue
        t = move(T, z)
        for i, a in enumerate(D):
            for j, b in enumerate(D):
                if z == ZERO and i == j:
                    continue
                bound = 0
                for p, q in product(a, b):
                    y = sub(add(q, t), p)
                    bound = max(bound, envelope(dot(y, y)))
                total += bound

    def integral(c):
        h = R-d-c
        assert h > 0
        return 1/h+c/h**2+c*c/(3*h**3)

    inner = F(total, 12*u)
    outer = 3*(integral(d+r0)+integral(d-r0))/(d**3*A**4)
    assert outer < F('.00690')
    return inner, outer


# A fixed positive diagonal W for each six-ring span question.
# First two rows allow only the critical composition. Last two include
# the two-Se option. The second and fourth rows cap external spans at 3.58.
RING_SPANS = (
    (False, False, 3708, (
        141468, 161569, 12060, 188975, 99180, 33125, 141468, 117637,
        12060, 57826, 99180, 117637, 99180, 57826, 12060, 117637,
        141468, 33125, 99180, 117637, 12060, 161569, 141468, 188975)),
    (False, True, 4004, (
        126900, 170575, 10222, 197222, 113466, 37129, 126900, 117451,
        10222, 48161, 113466, 129033, 81774, 65157, 12405, 117451,
        150568, 28026, 81774, 129033, 12405, 146587, 150568, 197222)),
    (True, False, 3807, (
        132765, 173452, 16990, 185121, 99370, 30599, 141309, 124524,
        49610, 64861, 109585, 124524, 99370, 64861, 16990, 107673,
        132765, 30599, 109585, 107673, 49610, 173452, 141309, 184381)),
    (True, True, 4328, (
        111559, 191181, 13742, 201832, 118639, 35261, 116209, 127201,
        46486, 46995, 133471, 145697, 76150, 77232, 18112, 111806,
        146596, 23374, 81187, 123561, 50091, 151000, 159889, 201284)),
)


def ring_rows():
    """Rows [B,D] of the six lifted classes.  Delete the last B-vertex."""
    for t, c, i in product(range(2), range(3), range(4)):
        a = 3*t+c
        b = 6+3*((t-(i == 3)) % 2)+(c-(i == 1)+(i == 2)+(i == 3 and t == 0)) % 3
        row = tuple(int(j == b)-int(j == a) for j in range(11))+mul(-1, shift(i))
        # 0 permanent one-Se, 1 optional one-Se, 2 variable long, 3 long.
        if i == 3 or i == (1-c) % 3:
            kind = 0
        elif i == 2-c:
            kind = 2 if c == 2 else 3
        else:
            kind = 1
        yield row, kind


def ring_gram(weights):
    """Schur determinant for the twelve Ge classes, with one gauge fixed."""
    rows, kinds = zip(*ring_rows())
    assert len(weights) == 24 and min(weights) > 0
    assert [kinds.count(k) for k in range(4)] == [12, 6, 2, 4]
    gram = [[sum(w*x[i]*x[j] for w, x in zip(weights, rows)) for j in range(14)]
            for i in range(14)]
    base = [x[:11] for x in gram[:11]]
    det_g, det_b = pd(gram), pd(base)
    assert min(det_g, det_b) > 0
    return rows, kinds, gram, base, det_g, det_b


def ring_span(spec):
    """Primal and dual certificates for endpoint distances alone.

    We use the matrix determinant lemma to compute each quadratic form
    against the inverse, without constructing an inverse or a square root.
    """
    variable, fixed, top, weights = spec
    rows, kinds, gram, base, det_g, det_b = ring_gram(weights)
    det_m = F(det_g, det_b)

    def increment(a, z):
        return pd([[s+z[i]*z[j] for j, s in enumerate(row)]
                   for i, row in enumerate(a)])

    eta = [F(increment(gram, x), det_g)-F(increment(base, x), det_b) for x in rows]
    assert all(v > 0 for v in eta)
    assert dot(eta, weights) == 3
    b, a, co = F('2.37'), F('2.35'), F('0.6')
    two = 4*b*b+a*a+4*a*b*co
    three = 4*(b*b+a*a+2*a*b*co)

    def limits(n):
        u = F(n, 1000)**2
        caps = (F('3.58')**2 if fixed else u, u, two if variable else three, three)
        return [caps[k] for k in kinds]

    v = 10/F('.03359')
    # Upper bound on achievable volume at the smaller cap.
    small = (dot(limits(top-1), weights)/3)**3/det_m
    # Lower bound on achievable volume at the larger cap.
    large = min(s/y for s, y in zip(limits(top), eta))**3/det_m
    assert small < v*v < large
    return (top-1)/1000, top/1000, sqrt(small), sqrt(large)


def ring_shift():
    """RMS movement for a three-to-two Se conversion of a uniform ring."""
    weights = (2954, 4778, 338, 5103, 2984, 905, 3041, 3162,
               1000, 1211, 3293, 3616, 1965, 1862, 426, 2859,
               3706, 613, 2069, 3153, 1000, 3831, 3991, 5064)
    _, kinds, _, _, det_g, det_b = ring_gram(weights)
    assert [w for w, k in zip(weights, kinds) if k == 2] == [1000, 1000]
    b, a, co = F('2.37'), F('2.35'), F('0.6')
    one = (2+2*co)*b*b
    two = 4*b*b+a*a+4*a*b*co
    three = 4*(b*b+a*a+2*a*b*co)
    assert two < F('6.431')**2
    for ext, rho, rms in [('3.58', '.03359', '6.813'),
                          ('3.58', '.03362', '6.790'),
                          ('3.60', '.03362', '6.555')]:
        caps = (F(ext)**2, one, F(rms)**2, three)
        total = sum(w*caps[k] for w, k in zip(weights, kinds))
        assert (total/3)**3*det_b < det_g*(10/F(rho))**2
    for target, fraction in [('6.431', '.169'), ('6.631', '.089')]:
        assert F('6.813')**2 > F(fraction)*three+(1-F(fraction))*F(target)**2
    return (F('6.813')-F('6.431'))/2


if __name__ == '__main__':
    for name in CASES:
        print(name, verify(name))
    print('Single-Se bridge lower bounds for common Ge skeletons:', obstruction())
    print('Quadratic minorant, model lower bounds:', tuple(map(float, check_minorant())))
    print('Neutron estimate, error envelope, missing coefficient:', neutron())
    print('Conditional upper bound:', float(upper()))
    print('Ring kernel with low density bound:', neutron(ring=True))
    a, b = ring_upper()
    print('Ring model ceiling, near and tail:', float(a), float(b))
    print('Ring experimental floor:', float(ring_lower()))
    for spec in RING_SPANS:
        print('Ring span threshold bracket and volume bounds:', ring_span(spec))
    print('Conditional endpoint RMS movement floor:', float(ring_shift()))
