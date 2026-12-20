"""Independent checks of ZD using full-cell velocities and all periodic images."""
from itertools import combinations, product
from math import atan, cos, sin, sqrt
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import periodic_energy as pe
from research import zigzag_density as zd

A = 2.37
B = 2.35
TOK = 2.65**3


def mid(u):
    return (u.l+u.r)/(2*zd.S)


def tilted(c, f, h):
    """Numerical Rodrigues rotation and independent product equality."""
    a = sqrt((A*A-c*c)/2)
    b = sqrt((B*B-f*f)/2)
    p, q = np.array([a, a, c]), np.array([b, b, -f])
    n = p/A
    alpha = 2*atan(h)
    qh = cos(alpha)*q+sin(alpha)*np.cross(n, q)+(1-cos(alpha))*n.dot(q)*n
    x, y = 2*p+q, 2*p+qh
    if h:
        t = (np.prod(y)-np.prod(x))/(2*y[2]*(y[1]-y[0])*(y[0]+y[1])/4)
        phi = atan(t)/2
    else:
        phi = 0.
    C, S = cos(phi), sin(phi)
    R = np.array([[C, -S, 0.], [S, C, 0.], [0., 0., 1.]])
    return R@p, R@x, R@y


def solve(c, h, target=TOK):
    lo, hi = 1.5, 1.7
    for j in range(56):
        f = (hi+lo)/2
        if np.prod(tilted(c, f, h)[1]) > target:
            lo = f
        else:
            hi = f
    return f, tilted(c, f, h)


def full(p, d):
    """Independently generate the cell from A-chain slots. Cut off at 2.75."""
    aa = np.asarray([x for x in product((0, 2), repeat=3) if sum(x) % 4 == 0])
    atoms = list(aa*d)+list((aa+1)*d)
    for x in aa:
        for s, t in product((-1, 1), repeat=2):
            u = np.array((s, t, s*t))
            atoms.extend([x*d+u*p, x*d+u*(d-p)])
    atoms = np.array(atoms) % (4*d)
    adj = [[] for _ in atoms]
    edges = []
    a, b = np.triu_indices(len(atoms), k=1)
    dr = atoms[b]-atoms[a]
    nearest = np.min(4*d)
    for shift in product((-1, 0, 1), repeat=3):
        v = dr+4*d*shift
        r = np.linalg.norm(v, axis=1)
        nearest = min(nearest, min(r[r > 2.75]))
        for k in np.where(r <= 2.75)[0]:
            i, j = a[k], b[k]
            assert i >= 8 or j >= 8
            assert abs(r[k]-(B if i >= 8 else A)) < 2e-13
            edges.append((i, j, v[k]))
            adj[i].append((j, v[k]))
            adj[j].append((i, -v[k]))
    assert len(edges) == 48 and [len(z) for z in adj] == [4]*8+[2]*32
    K = []

    def put(legs):
        row = np.zeros((40, 3))
        load = 0.
        for i, j, v, diff in legs:
            row[i] -= diff
            row[j] += diff
            load += (diff[0]*v[1]+diff[1]*v[0])/2
        K.append(np.r_[row[1:].ravel(), load])

    for i, j, v in edges:
        put([(i, j, v, v/np.linalg.norm(v))])
    for i, arms in enumerate(adj):
        for (j, x), (k, y) in combinations(arms, 2):
            dx, dy = pe.d_bend(x, y)
            put([(i, j, x, dx), (i, k, y, dy)])
    for j, k, v in edges:
        for (i, x), (m, y) in product(adj[j], adj[k]):
            if i == k or m == j:
                continue
            dx, dv, dy = pe.d_twist(x, v, y)
            put([(j, i, x, dx), (j, k, v, dv), (k, m, y, dy)])
    assert len(K) == 240
    return nearest, np.array(K)


def reduced(c, f, h, typ):
    c, f, h = (zd.it(str(v)) for v in (c, f, h))
    _, _, parts = zd.geom(c, f, h)
    p, d = zd.vectors(c, parts, typ)
    rows, w = zd.entry_rows(c, f, p, d)
    d1, d2 = zd.cb(rows, w, 5)
    c1, c2 = zd.cb(rows, w, 4)
    c0 = zd.det(rows[:4])**2
    for x in w[:4]:
        c0 = c0*x
    if typ == 'Q':
        exact = 64*d[2]**2*h**2/(zd.A**4*zd.B**2*(1+h**2)**2)
        assert abs(mid(c0)-mid(exact)) < 1e-26
    else:
        assert c0.l == 0 and c0.r <= 1
    return tuple(mid(v) for v in (c0, c1, c2, d1, d2))


class Density(unittest.TestCase):
    def test_directed_certificate(self):
        zd.short_pair_test()
        for name in zd.CASES:
            zd.certify(name)

    def test_full_cell(self):
        for name, (cv, _, _) in zd.CASES.items():
            c = mid(cv)
            for h in (0., .001, .01):
                f, (p, x, y) = solve(c, h)
                for typ, d in zip(('P', 'Q'), (x, y)):
                    self.assertAlmostEqual(np.prod(d), TOK, places=10)
                    dist, K = full(p, d)
                    self.assertGreater(dist, 3.40 if name == 'Se98' else 3.35)
                    c0, c1, c2, d1, d2 = reduced(c, f, h, typ)
                    if h == 0:
                        sig, rate, mass, fast, inst = map(mid, zd.transition(
                            zd.geom(cv, zd.it(str(f)), zd.it(0))[2]))
                        self.assertAlmostEqual(d1/(4*TOK*c1), mass)
                        self.assertAlmostEqual(c1/(c1+c2), fast)
                        self.assertAlmostEqual((d1+d2)/(4*TOK*(c1+c2)), inst)
                    for lam in (0., 1.e-7, .5):
                        m = K.copy()
                        m[128:] *= sqrt(lam)
                        U, L = m[:, :-1], m[:, -1]
                        u = np.linalg.lstsq(U, L, rcond=1.e-11)[0]
                        want = np.sum((np.einsum("ij,j->i", U, u)-L)**2)/(64*TOK)
                        if not lam:
                            got = d1/(4*TOK*c1) if typ == 'P' or not h else 0.
                        else:
                            got = (d1+lam*d2)*lam/(4*TOK*(c0+c1*lam+c2*lam*lam))
                        self.assertAlmostEqual(want, got, places=9)

    def test_slow_rate(self):
        for name, (cv, _, root) in zd.CASES.items():
            sig, rate, mass, fast, inst = map(mid, zd.transition(zd.geom(cv, root, zd.it(0))[2]))
            c = mid(cv)
            for h in (.001, .0001):
                f, _ = solve(c, h)
                u, v, w, j, k = reduced(c, f, h, 'Q')
                x, y = v+2*u, w+v+u
                rho = 2*u/(x+sqrt(x*x-4*u*y))
                rho2 = x/y-rho
                slowmass = (j+k)/(4*TOK*y)*(j/(j+k)-rho)/(rho2-rho)
                self.assertLess(abs(rho/h**2-rate), 2e-6)
                self.assertLess(abs(slowmass-mass), 1e-6)
                self.assertLess(abs(rho2-fast), 2e-5)


if __name__ == '__main__':
    unittest.main()
