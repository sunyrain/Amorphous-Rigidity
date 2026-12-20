"""Explicit two-Se diamond and laminate from LOCAL_ELASTIC_LIMIT, section 6.

The elastic constants are model values per cubic cell. The optional finite
laminate comparison uses periodic boundaries and is only an illustration.
"""
from itertools import combinations, product
from math import sqrt
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
try:
    from .periodic_energy import mandel, d_bend, d_twist
except ImportError:
    from periodic_energy import mandel, d_bend, d_twist


def cell():
    """Positions in units of 1/30 including the image selected for each slot."""
    a = [np.array(x, dtype=int)*60 for x in product([0, 1], repeat=3) if sum(x) % 2 == 0]
    pts = a + [x+30 for x in a]
    code = {tuple(x): i for i, x in enumerate(pts)}
    edges = []
    zero = (0, 0, 0)
    for i, x in enumerate(a):
        for s, t in product([-1, 1], repeat=2):
            d = np.array([s, t, s*t])
            y = x + d*30
            shift = tuple(map(int, y//120))
            j = code[tuple(y % 120)]
            k = len(pts)
            pts.extend([x+d*[10, 11, 9], x+d*[20, 19, 21]])
            edges.extend([(i, k, zero), (k, k+1, zero), (k+1, j, shift)])
    return np.array(pts, dtype=int), edges


def rows():
    """Real length, bend and dihedral differential of each path once."""
    pts, edges = cell()
    adj = [[] for _ in pts]
    for i, j, q in edges:
        adj[i].append((j, np.array(q)))
        adj[j].append((i, -np.array(q)))

    def leg(i, j, q):
        return (pts[j]-pts[i]+120*np.array(q))/30.

    o = np.zeros(3, dtype=int)
    for i, j, q in edges:
        x = leg(i, j, q)
        yield 'stretch', [(i, j, o, np.array(q), x, x/np.linalg.norm(x))]
    for i, a in enumerate(adj):
        for (j, g), (k, h) in combinations(a, 2):
            x, y = leg(i, j, g), leg(i, k, h)
            dx, dy = d_bend(x, y)
            yield 'bend', [(i, j, o, g, x, dx), (i, k, o, h, y, dy)]
    for j, k, q in edges:
        for i, g in adj[j]:
            if i == k:
                continue
            for l, f in adj[k]:
                if l == j:
                    continue
                x, h, y = leg(j, i, g), leg(j, k, q), leg(k, l, f)
                dx, dh, dy = d_twist(x, h, y)
                yield 'twist', [(j, i, o, g, x, dx), (j, k, o, np.array(q), h, dh),
                                (k, l, np.array(q), q+f, y, dy)]


def blocks():
    rr, cc, vv, zz = [], [], [], []
    affine, torsion = [], []
    for r, (typ, legs) in enumerate(rows()):
        w = np.zeros(6)
        for i, j, g, h, x, u in legs:
            w += mandel(x, u)
            for a, sign, shift in [(i, -1, g), (j, 1, h)]:
                for b in range(3):
                    rr.append(r)
                    cc.append(3*a+b)
                    vv.append(sign*u[b])
                    zz.append(tuple(shift))
        affine.append(w)
        torsion.append(typ == 'twist')
    return tuple(map(np.array, (rr, cc, vv, zz, affine, torsion)))


def array(direction=0, weights=(1.,), lam=1.):
    """direction = 0,1,2, one period along this axis."""
    r, c, v, shift, affine, torsion = blocks()
    w = np.asarray(weights)
    n = len(w)
    ncols = 3*len(cell()[0])
    nrows = len(affine)
    ii = np.tile(r, n)+np.repeat(np.arange(n)*nrows, len(r))
    jj = np.tile(c, n)+ncols*((np.tile(shift[:, direction], n)
                            + np.repeat(np.arange(n), len(r))) % n)
    scales = np.sqrt((w[:, None]*np.where(torsion, lam, 1.)[None, :]).ravel())
    mat = sparse.coo_matrix((scales[ii]*np.tile(v, n), (ii, jj)),
                            shape=(nrows*n, ncols*n)).tocsc()
    return mat[:, 3:], np.tile(affine, (n, 1))*scales[:, None]


def stiffness(direction=0, weights=(1.,), lam=1.):
    mat, b = array(direction, weights, lam)
    chol = splu((mat.T @ mat).tocsc())
    x = chol.solve(mat.T @ b)
    r = b-mat @ x
    return r.T @ r / len(weights)


def sample(m, k=4., lam=1.):
    w = [1.]*m+[k]*m
    base = stiffness(lam=lam)[3, 3]
    return [stiffness(axis, w, lam)[3, 3]/base for axis in (0, 2)]


if __name__ == '__main__':
    w = stiffness()
    print('Unit engineering shear energy coefficient per cell', w[3, 3]/2)
    print('thickness   normal_x   normal_z')
    for m in [1, 2, 4, 8, 16, 32]:
        print(m, *sample(m))
