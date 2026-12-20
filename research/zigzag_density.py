"""Enclosures for ZD. Python 3.10+, standard library, no optimization mode.

Only the final printed decimals are for display. Every bound used by an
assertion is checked by directed rounding on integers. Domain includes
0 <= tan(theta/2) <= .01 and .03358477 <= number density <= .03359.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial, isqrt

S = 10**32


class I:
    __slots__ = "l", "r"

    def __init__(self, l, r):
        assert type(l) is int and type(r) is int and l <= r
        self.l, self.r = l, r

    def __repr__(self):
        return f"[{self.l/S:.16g},{self.r/S:.16g}]"

    def __neg__(self):
        return I(-self.r, -self.l)

    def __add__(self, y):
        y = it(y)
        return I(self.l+y.l, self.r+y.r)
    __radd__ = __add__

    def __sub__(self, y):
        return self+-it(y)

    def __rsub__(self, y):
        return -self+it(y)

    def __mul__(self, y):
        y = it(y)
        v = (self.l*y.l, self.l*y.r, self.r*y.l, self.r*y.r)
        return I(min(v)//S, -((-max(v))//S))
    __rmul__ = __mul__

    def inv(self):
        assert self.l*self.r > 0
        return I(S*S//self.r, -((-S*S)//self.l))

    def __truediv__(self, y):
        return self*it(y).inv()

    def __rtruediv__(self, y):
        return it(y)*self.inv()

    def __pow__(self, n):
        if n == 2:
            lo = min(self.l**2, self.r**2) if self.l*self.r > 0 else 0
            hi = max(self.l**2, self.r**2)
            return I(lo//S, -((-hi)//S))
        assert type(n) is int and n >= 0
        if n < 2:
            return self if n else it(1)
        a = (self**(n//2))**2
        return a*self if n % 2 else a

    def sqrt(self):
        assert self.l >= 0
        t = isqrt(self.r*S)
        return I(isqrt(self.l*S), t+int(t*t < self.r*S))

    def within(self, a, b):
        assert it(a).r < self.l <= self.r < it(b).l, (a, self, b)
        return self


def it(x, y=None):
    if y is not None:
        return I(it(x).l, it(y).r)
    if isinstance(x, I):
        return x
    assert isinstance(x, (int, str, Q))
    q = Q(x)*S
    return I(q.numerator//q.denominator, -((-q.numerator)//q.denominator))


A, B = it("2.37"), it("2.35")
V0 = it("2.65")**3
VDOMAIN = 5/(8*it(".03358477", ".03359"))
HDOMAIN = it(0, ".01")
CASES = {
    # vertical p, uniform bracket of f, bracket of f at h=0 and V0
    "Se98": (it("1.45"), it("1.63917", "1.63934"),
             it("1.63919523082594703", "1.63919523082594704")),
    "Ge109": (A/it(3).sqrt(), it("1.56102", "1.56121"),
              it("1.56106867149486", "1.56106867149489"))
}


def acos_range_cos(deg):
    """Cosine interval in degrees on [0, 120]."""
    assert 0 <= Q(deg) <= 130
    # Machin identity, with alternating-series intervals.
    def atan1(n):
        a = sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(16))
        return it(a, a+Q(1, 33*n**33))
    x = (16*atan1(5)-4*atan1(239))*Q(deg)/180
    v = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(13))
    return v+it(-1, 1)*x**25/factorial(25)


def angle_in(cosine, lo, hi):
    assert acos_range_cos(hi).r < cosine.l <= cosine.r < acos_range_cos(lo).l, (
        cosine, lo, hi)


def geom(c, f, h, target=V0):
    """Return F, dF/df and auxiliary intervals; differentiate explicitly."""
    a = ((A**2-c**2)/2).sqrt()
    b = ((B**2-f**2)/2).sqrt()
    H, J, R = 2*a+b, 2*c-f, a*f+b*c
    k = 2/(A**2*(1+h**2))
    u, t = k*R*h, k*R*h**2
    v, z = H-c*t, J+2*a*t
    P = H*c+R
    Z = A**2+c**2
    N = 2*(a*H**2-J*P)+(Z*J-4*a*P)*t+2*a*Z*t**2
    D = 2*v*A*z
    assert D.l > 0
    r = h*N/D
    s = (1+r**2).sqrt()
    F = H**2*J-target*s
    db = -f/(2*b)
    dR = a+c*db
    dt = k*dR*h**2
    dP = c*db+dR
    dv, dz = db-c*dt, -1+2*a*dt
    dn = (2*(2*a*H*db+P-J*dP)+(-Z-4*a*dP)*t
          +(Z*J-4*a*P)*dt+4*a*Z*t*dt)
    dr = h*dn/D-r*(dv/v+dz/z)
    dF = 2*H*J*db-H**2-target*r*dr/s
    co = ((1+1/s)/2).sqrt()
    si = r/(2*co*s)
    return F, dF, (a, b, H, J, R, v, z, u, co, si, r)


def certify_root(c, bracket, h, target):
    F0 = geom(c, I(bracket.l, bracket.l), h, target)[0]
    F1 = geom(c, I(bracket.r, bracket.r), h, target)[0]
    _, df, parts = geom(c, bracket, h, target)
    assert F0.l > 0 and F1.r < 0 and df.r < 0, (F0, F1, df)
    return df, parts


def vectors(c, parts, state):
    a, b, H, J, R, v, z, u, co, si, r = parts
    p = (a*(co-si), a*(co+si), c)
    if state == "P":
        d = (H*(co-si), H*(co+si), J)
    else:
        assert state == "Q"
        d = (v*(co-si)-A*u*(co+si), v*(co+si)+A*u*(co-si), z)
    return p, d


def sites():
    """Positions n*d+s*p relative to a 4*d orthorhombic registry lattice."""
    aa = [x for x in product((0, 2), repeat=3) if sum(x) % 4 == 0]
    bb = [tuple(i+1 for i in x) for x in aa]
    zero = (0, 0, 0)
    out = [(n, zero) for n in aa+bb]
    for n in aa+bb:
        for s, t in product((-1, 1), repeat=2):
            out.append((n, (s, t, s*t*(1 if n in aa else -1))))
    assert len(set(out)) == 40
    return out


@lru_cache(maxsize=1)
def classes():
    """Collect all gains before comparing any distances. Mirror coordinate
    signs only, no exchange between directions and no nearest-image rule.
    """
    res = Counter()
    starts = [(n, s) for n, s in sites()]
    for i, j in combinations(range(40), 2):
        u, v = starts[i]
        w, x = starts[j]
        for g in product(range(-2, 3), repeat=3):
            key = []
            for l in range(3):
                y = w[l]-u[l]+4*g[l]
                z = x[l]-v[l]
                key.append((-y, -z) if y < 0 else (y, z if y else abs(z)))
            typ = int(i < 8)+int(j < 8)
            key = tuple(key)
            if typ == 1 and key == ((0, 1),)*3:
                tag = "GS"
            elif typ == 0 and key == ((1, -2),)*3:
                tag = "SS"
            elif typ == 0 and key[2] == (4, -2) and sorted(key[:2]) == [(0, 0), (0, 2)]:
                tag = "extra"
            else:
                tag = ("nnSS", "nnGS", "nnGG")[typ]
            res[tag, key] += 1
    assert sum(res.values()) == 780*125
    return res


def distances(p, d):
    for i in range(3):
        assert d[i].l > S and p[i].l > S
        # Ignore i=j and images outside [-2,2]^3 only after this check.
        assert (4*d[i]).l > it("4.6").r
        assert (9*d[i]-2*p[i]).l > it("7.6").r
    count = Counter()
    # An atom's own translated images, for Ge and Se alike.
    own = min(((4*b)**2).l for b in d)
    shortest = {"nnGG": own, "nnSS": own}
    squares = [{(n, w): (n*d[i]+w*p[i])**2
                for n in range(12) for w in range(-2, 3)} for i in range(3)]
    for (tag, key), m in classes().items():
        count[tag] += m
        if tag in ("GS", "SS"):
            continue
        s = sum(squares[i][k].l for i, k in enumerate(key))
        shortest[tag] = min(shortest.get(tag, s), s)
    assert (count["GS"], count["SS"], count["extra"]) == (32, 16, 32)
    return {k: I(v, v).sqrt().l for k, v in shortest.items()}


def transition(parts):
    a, b, H, J, R, _, _, _, _, _, _ = parts
    f = (B**2-2*b**2).sqrt()
    sigma = 8*a**2/A**2+4*b**2/B**2+f**2+J**2/2
    r = A**2/(2*a**2)
    slow = 8*J**2*a**2*R**2/(3*A**4*H**2*sigma)
    mass = 1/(4*J*sigma)
    fast = 1/(1+r*(1-J**2/(2*sigma)))
    inst = mass*(1+r)*fast
    return sigma, slow, mass, fast, inst


def certify(name, show=False):
    c, frange, root = CASES[name]
    res = {}
    for nominal in (True, False):
        f, h, target = ((root, it(0), V0) if nominal else
                        (frange, HDOMAIN, VDOMAIN))
        df, parts = certify_root(c, f, h, target)
        if show:
            print(name, "nominal" if nominal else "interval", "dF", df)
            print("a b H J R", parts[:5], "tan2phi", parts[-1])
        if nominal:
            out = transition(parts)
            res["base"] = out
            if show:
                print("sigma, slow/h^2, mass, fast, inst", out)
        for state in (("P",) if nominal else ("P", "Q")):
            p, d = vectors(c, parts, state)
            vv = distances(p, d)
            res["nominal" if nominal else state] = vv
            if show:
                print(state, 'lower distances', {k: value/S for k, value in vv.items()})
            if name == "Se98":
                for x in p:
                    angle_in(2*x**2/A**2-1, "104.55", "112.25")
                angle_in((c*f-2*parts[0]*parts[1])/(A*B), "98.04", "98.06")
                if nominal:
                    angle_in((c*f-2*parts[0]*parts[1])/(A*B), "98.050", "98.051")
                df.within("-21.432", "-21.426")
                expected = ("3.409133", "3.74934", "3.56360", "5.04321") if nominal else (
                    "3.4019", "3.7431", "3.5278", "5.0426")
            else:
                for x in p:
                    angle_in(2*x**2/A**2-1, "109.07", "109.87")
                angle_in((c*f-2*parts[0]*parts[1])/(A*B), "103.10", "103.11")
                df.within("-21.713", "-21.706")
                expected = ("3.36941", "3.59900", "3.69670", "4.7022") if nominal else (
                    "3.3582", "3.5760", "3.6550", "4.7017")
            for kind, bound in zip(("extra", "nnSS", "nnGS", "nnGG"), expected):
                assert vv[kind] > it(bound).r, (kind, vv[kind], bound)
            if not nominal:
                margin = gap = S*10**8
                for j in range(32):
                    hsub = it(Q(j, 3200), Q(j+1, 3200))
                    _, _, cp = geom(c, f, hsub, target)
                    pp, dd = vectors(c, cp, state)
                    k, g = response(c, f, pp, dd, state)
                    margin, gap = min(k, margin), min(g.l, gap)
                if show:
                    print(state, 'min coefficient and gap bounds', margin/S, gap/S)
                assert margin > 16*S and gap > it(".86").r
    return res


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def entry_rows(c, f, p, d):
    """Seven rows in (99.4), admitting a non-regular Ge tetrahedron."""
    a = ((A**2-c**2)/2).sqrt()
    b = ((B**2-f**2)/2).sqrt()
    R = a*f+b*c
    omega = 2*a*b-c*f
    q = tuple(u-2*v for u, v in zip(d, p))
    K, K3 = 2*R**2, 8*a**2*c**2
    w = [2/A**2, 1/B**2, 2/K, 1/K3]+[2*A**2]*3

    def signs(i, u):
        return tuple((1 if i == j else -1)*x for j, x in enumerate(u))

    def minus(v, t, u):
        return tuple(i-t*j for i, j in zip(v, u))

    columns = []
    for col in range(5):
        x1, x2, x3, u, g = [int(i == col) for i in range(5)]
        x = (x1, x2, x3)
        y = (d[1]*g/2-2*x1, d[0]*g/2-2*x2, u)
        px, qy = dot(p, x), dot(q, y)
        ss = [px, qy, dot(p, y)+dot(q, x)-omega*(px/A**2+qy/B**2),
              2*dot(signs(2, p), x)-2*(2*c**2-A**2)*px/A**2]
        j0 = dot(cross(p, q), minus(y, omega/A**2, x))/K
        for i in range(3):
            k = 2*p[i]**2-A**2
            xs = signs(i, x)
            if i != 2:
                xs = tuple(-v for v in xs)
            ji = dot(cross(p, signs(i, p)), minus(xs, k/A**2, x))/(A**4-k**2)
            ss.append(j0-ji)
        columns.append(ss)
    return tuple(zip(*columns)), w


def det(rows):
    @lru_cache(None)
    def sub(cols):
        if len(cols) == 1:
            return rows[-1][cols[0]]
        return sum((-1)**j*rows[-len(cols)][k]*sub(cols[:j]+cols[j+1:])
                   for j, k in enumerate(cols))
    return sub(tuple(range(len(rows))))


def cb(rows, w, n):
    """Coefficients of powers one and two in the weighted Gram determinant."""
    coeff = [it(0), it(0)]
    for ids in combinations(range(7), n):
        j = sum(i >= 4 for i in ids)
        if j not in (1, 2):
            continue
        val = det([rows[i] for i in ids])**2
        for i in ids:
            val = val*w[i]
        coeff[j-1] += val
    return tuple(coeff)


def response(c, f, p, d, state, show=False):
    rows, w = entry_rows(c, f, p, d)
    C1, C2 = cb(rows, w, 4)
    D1, D2 = cb(rows, w, 5)
    c0 = 64*d[2]**2*HDOMAIN**2/(A**4*B**2*(1+HDOMAIN**2)**2)
    if state == "P":
        c0 = it(0)
    q = D1/D2
    gap = q*(C1-q*C2)-c0
    if show:
        print(state, 'C1 C2 D1 D2 q gap', C1, C2, D1, D2, q, gap)
    return min(C1.l, C2.l, D1.l, D2.l), gap


def short_pair_test():
    """A necessary angle for the entire orthorhombic Ge class, in Å."""
    V = 5/(8*it(".03359"))
    r = it("3.865")
    assert (3**3*V**2).l > (it("4.58")**6).r
    assert (8*V/(2*A+B)).l > (it("4.58")**2).r
    s = r/4
    lower = 2*V/s+s**2
    lower.within("39.44691", "39.44692")
    angle_in((4*A**2+B**2-lower)/(4*A*B), "120.948", "120.949")
    assert (4*A**2+B**2+2*A*B).r < lower.l
    s0 = it("3.895")/4
    assert (2*V/s0+s0**2).l > (4*A**2+B**2+2*A*B).r


def finite_sample(name, h, target=V0):
    """An enclosed pair of Maxwell weights and rates at the chosen h."""
    c, bounds, _ = CASES[name]
    f = bounds
    h = it(h)
    for _ in range(58):
        m = (f.l+f.r)//2
        a = geom(c, I(m, m), h, target)[0]
        if a.l > 0:
            f = I(m, f.r)
        elif a.r < 0:
            f = I(f.l, m)
        else:
            break
    _, parts = certify_root(c, f, h, target)
    out = {}
    for state in ("P", "Q"):
        p, d = vectors(c, parts, state)
        rows, w = entry_rows(c, f, p, d)
        C1, C2 = cb(rows, w, 4)
        D1, D2 = cb(rows, w, 5)
        C0 = (64*d[2]**2*h**2/(A**4*B**2*(1+h**2)**2)
              if state == "Q" else it(0))
        r, t = C1+2*C0, C0+C1+C2
        slow = 2*C0/(r+(r**2-4*C0*t).sqrt())
        fast = r/t-slow
        inst = (D1+D2)/(4*target*t)
        slowmass = inst*(D1/(D1+D2)-slow)/(fast-slow)
        out[state] = (slow, slowmass, fast, inst)
    return out


def main():
    short_pair_test()
    c = CASES["Se98"][0]
    df, zero = certify_root(c, it("1.63919522", "1.63919524"), it(0), V0)
    df.within("-21.429", "-21.428")
    nominal = CASES["Se98"][2]
    _, data = certify_root(c, nominal, it(0), V0)
    a, b, H, J = data[:4]
    (4*a**2+(4*J-2*c)**2).sqrt().within("3.40913302919005", "3.40913302919006")
    for name in CASES:
        certify(name, True)
        for h in (".01", ".001"):
            poles = finite_sample(name, h)
            assert poles["P"][0].r == 0
            print(name, h, "permanent", poles["P"][1],
                  "Q slow time", 1/poles["Q"][0], "Q slow mass", poles["Q"][1])


if __name__ == "__main__":
    main()
