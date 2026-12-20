"""Inversion-reduced shear in the four-arm comparison of Theorem 101."""
from itertools import product, combinations
from math import sqrt
import numpy as np
from scipy.optimize import brentq
try:
    from .local_elastic_limit import d_bend, d_twist
except ImportError:
    from local_elastic_limit import d_bend, d_twist


R, S = 2.37, 2.35
B = 1.45
A = sqrt((R**2-B**2)/2)
W = 2.65**3
SIG = np.array([(s, t, s*t) for s, t in product([-1., 1.], repeat=2)])
HARD = np.array([-1., 1., 1., 1.])
SOFT = SIG[:, 0].copy()


def geometry(r, sigma, physical=True):
    if physical:
        a, b = A, B
        def f1(f):
            c = sqrt((S*S-f*f)/2-r*r)
            return (2*a+c)**2*(2*b-f)-W
        f = brentq(f1, 1.62, 1.66, xtol=1.e-15)
        c = sqrt((S*S-f*f)/2-r*r)
    else:
        a, b = 1., 1.
        k = 235/237
        # Rotation about (1,1,1), with r denoting the transverse component.
        c = (k+sqrt(4*k*k-3*r*r))/3
        f = 2*c-k
    p = SIG*[a, a, b]
    q = SIG*np.column_stack((c-r*sigma, c+r*sigma, -f*np.ones(4)))
    d = 2*p+q
    L = np.einsum('ij,ik->jk', d, SIG)
    return p, q, d, L


def rows(r, sigma, physical=True):
    p, q, d, L = geometry(r, sigma, physical)
    # z = [the changes of the four first bond vectors (3 each),
    #      relative Ge translation u (3), engineering shear (1)].
    eye = np.eye(16)
    x = eye[:12].reshape(4, 3, 16)
    y = -2*x-eye[None, 12:15]
    y[:, 0, -1] = d[:, 1]/2
    y[:, 1, -1] = d[:, 0]/2
    def dot(a, b):
        return np.einsum('i,ij->j', a, b)
    def length(a, da):
        return dot(a, da)/np.linalg.norm(a)
    def bend(a, b, va, vb):
        u, v = d_bend(a, b)
        return dot(u, va)+dot(v, vb)
    strong, torsion = [], []
    for j in range(4):
        strong += [sqrt(2)*length(p[j], x[j]), length(q[j], y[j]),
                   sqrt(2)*bend(-p[j], q[j], -x[j], y[j])]
        for k in range(4):
            if j == k:
                continue
            f, g, h = d_twist(p[k], p[j], q[j])
            torsion.append(sqrt(2)*(dot(f, x[k])+dot(g, x[j])+dot(h, y[j])))
    for j, k in combinations(range(4), 2):
        strong.append(sqrt(2)*bend(p[j], p[k], x[j], x[k]))
    factor = sqrt(4/np.linalg.det(L))
    return np.array(strong)*factor, np.array(torsion)*factor


def response(r, sigma, lam=0., physical=True):
    m, t = rows(r, sigma, physical)
    full = np.vstack([m, np.sqrt(lam)*t])
    x, *_ = np.linalg.lstsq(full[:, :15], -full[:, 15], rcond=1.e-14)
    err = np.einsum('ij,j->i', full, np.r_[x, 1.])
    return sum(err*err)


def constants(physical=True):
    p, q, d, L = geometry(0., SOFT, physical)
    a, _, b = p[-1]
    H, _, J = d[-1]
    K = H*b-J*a
    D = -K*H/J
    ell = -K*D/(2*a*b)
    m = response(0., SOFT, 0., physical)
    torsion = 96*np.linalg.norm(p[-1])**2*H**2/(K**2*np.linalg.det(L))
    alpha = m/(torsion*ell**2)
    return m, torsion, ell, alpha


if __name__ == '__main__':
    for physical in (True, False):
        coeff = constants(physical)
        print('length variant', physical, 'm, d, ell, alpha', coeff)
        for h in [1.e-2, 1.e-3, 1.e-4]:
            lam = h**4*coeff[-1]
            print('r', h,
                  'hard(0)', response(h, HARD, 0., physical),
                  'soft(0)', response(h, SOFT, 0., physical),
                  'soft(crossover)', response(h, SOFT, lam, physical),
                  'hard(crossover)', response(h, HARD, lam, physical))
