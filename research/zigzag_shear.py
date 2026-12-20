"""Exact two-Se zigzag shear, including all bends and signed dihedral rows.

All entries used by verify() are rational. Squared derivative factors remove
the square roots. The final table of pole locations alone uses floating point.
"""
from fractions import Fraction as Q
from math import sqrt, atan, degrees

P = (1, 1, 1)
SIGNS = ((1, -1, -1), (-1, 1, -1), (-1, -1, 1))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def norm2(a):
    return dot(a, a)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def mul(a, b):
    return tuple(a*x for x in b)


def signs(s, v):
    return tuple(i*j for i, j in zip(s, v))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def geometry(h):
    h = Q(h)
    q = mul(1/(1+3*h*h), (1-h*h-4*h, 1-h*h+4*h, 5*h*h-1))
    return P, q


def span(p, q):
    return tuple(2*a+b for a, b in zip(p, q))


def bend(p, x, q, y):
    return dot(x, q)+dot(p, y)-dot(p, q)*(Q(dot(p, x), norm2(p))+Q(dot(q, y), norm2(q)))


def spin(p, x, q, y):
    n = cross(p, q)
    return Q(dot(n, sub(y, mul(Q(dot(p, q), norm2(p)), x))), norm2(n))


def columns(p, q, v):
    x = v[:3]
    d = span(p, q)
    y = (Q(d[1]*v[4], 2)-2*x[0], Q(d[0]*v[4], 2)-2*x[1], v[3])
    z = SIGNS[-1]
    a = [dot(p, x), dot(q, y), bend(p, x, q, y),
         bend(p, x, signs(z, p), signs(z, x))]
    b = [spin(p, x, q, y)-spin(p, x, signs(s, p), mul(s[2], signs(s, x)))
         for s in SIGNS]
    return a+b


def forms(p, q):
    cols = [columns(p, q, [int(i == j) for i in range(5)]) for j in range(5)]
    rows = list(zip(*cols))
    weights = [Q(2, norm2(p)), Q(1, norm2(q)), Q(2, norm2(cross(p, q))),
               Q(1, norm2(cross(p, signs(SIGNS[-1], p))))]+[2*norm2(p)]*3

    def matrix(indices):
        return [[sum(weights[k]*rows[k][i]*rows[k][j] for k in indices)
                 for j in range(5)] for i in range(5)]
    return matrix(range(4)), matrix(range(4, 7))


def det(a):
    m = [list(map(Q, r)) for r in a]
    value = 1
    for i in range(len(m)):
        j = next((j for j in range(i, len(m)) if m[j][i]), None)
        if j is None:
            return 0
        if j != i:
            m[i], m[j] = m[j], m[i]
            value = -value
        value *= m[i][i]
        for j in range(i+1, len(m)):
            u = m[j][i]/m[i][i]
            for k in range(i+1, len(m)):
                m[j][k] -= u*m[i][k]
    return value


def minors(pair, lam):
    a, b = pair
    m = [tuple(t+lam*z for t, z in zip(x, y)) for x, y in zip(a, b)]
    return det(m), det([r[:4] for r in m[:4]])


def coeff(c):
    a = Q(19*c**4+58*c**3-c*c-700*c+1500, 16)
    b = Q(13*c**4-18*c**3-63*c*c-228*c+2180, 24)
    g = Q((1+c)*(5-3*c)*(2+c)**2, 9)
    x = c*c-3*c+5
    return a, b, g, x


def theory(c, l):
    a, b, g, x = coeff(c)
    return l*(3*l+2)*x*x, g+b*l+a*l*l


def verify():
    # Clear (1+3h^2)^20. Each entry is over (1+3h^2)^4
    # with numerator of degree <= 8; minors have lambda-degree <= 5.
    for n in range(-20, 21):
        p, q = geometry(Q(n, 17))
        assert norm2(q) == 3 and dot(p, q) == 1
        mat = forms(p, q)
        for l in range(6):
            assert minors(mat, l) == theory(q[2], l)
    # A different, cubic geometry from Theorem 96.
    p = mul(Q(1, 30), (10, 11, 9))
    q = sub(P, mul(2, p))
    pair = forms(p, q)
    for l in range(6):
        f, g = minors(pair, l)
        assert f == Q(58320000*l*(1849297*l+1337050), 455051597)
        assert g == Q(10800*(476767063544518*l*l+386901906495775*l+46328782500),
                      5290884918319)
    return 42*6


def verify_ratio(k=Q(235, 237)):
    """Fixed rational length ratio, determinant proof in h and lambda."""
    k = Q(k)
    assert k > 0
    for i in range(-20, 21):
        p, q0 = geometry(Q(i, 23))
        q = mul(k, q0)
        d = span(p, q)
        pair = forms(p, q)
        m0 = (q0[0]-q0[1])**2*d[2]**2/(9*k*k)
        assert minors(pair, 0)[1] == m0
        assert minors(pair, Q(-2, 3))[1] == -d[2]**2*(d[0]+d[1])**2/(6*k**4)
        gp, gm = [minors(pair, l)[1] for l in (1, -1)]
        a, b = (gp+gm)/2-m0, (gp-gm)/2
        if i == 0:
            assert a == 3*(k+2)**2*(k*k+4)/k**4
            assert b == (k+2)**2*(3*k*k-4*k+12)/k**4
        for l in range(6):
            f, g = minors(pair, l)
            assert f == (d[0]*d[1])**2*l*(3*l+2)/k**4
            assert g == m0+b*l+a*l*l
    return True


def rates(h):
    _, q = geometry(h)
    a, b, g, x = coeff(q[2])
    volume = 64*x*(2+q[2])
    c0, c1, c2 = map(float, (g, b+2*g, a+b+g))
    slow = 2*c0/(c1+sqrt(c1*c1-4*c0*c2))
    fast = c1/c2-slow
    total = float(80*x*x/((a+b+g)*volume))
    first = total*(.4-slow)/(fast-slow)
    return slow, fast, first, total-first


if __name__ == '__main__':
    print('exact parameter pairs', verify())
    print('second length ratio', verify_ratio())
    print('h, angle, slow rate, fast rate, slow weight, fast weight')
    for h in (Q(0), Q(1, 1000), Q(1, 200), Q(1, 100)):
        print(h, degrees(2*atan(sqrt(3)*float(h))), *rates(h))
