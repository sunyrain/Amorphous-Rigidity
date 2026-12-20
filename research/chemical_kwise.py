"""Finite arithmetic supporting CHEMICAL_KWISE.md, Python standard library.

The reported h for positivity of the *sampling law* is not a bound on the
small-h range needed by the infinite-volume rigidity theorem.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod, isqrt

if __package__:
    from .chemical_strip import minus, redundant, positive_heights, tight_negative
else:
    from chemical_strip import minus, redundant, positive_heights, tight_negative


def design(k):
    """Smallest L with n_-(90L)>k, and a conservative support radius."""
    if not isinstance(k, int) or k < 2:
        raise ValueError("k must be an integer >= 2")
    lo, hi = 0, 1
    while minus(90*hi-1) <= k:
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        m = (lo+hi)//2
        if minus(90*m-1) > k:
            hi = m
        else:
            lo = m
    L = hi
    s = 90*L-1
    nminus, nplus = minus(s), redundant(s)
    widths = packet_widths(L)
    return {"k": k, "L": L, "P": 90*L, "n_minus": nminus, "n_plus": nplus,
            "widths": widths, "theta": selector_rate(widths), "g": 200*L, "a": 1,
            "radius_in_centi_angstrom": radius_centi(k),
            "sampling_positivity_only": F(1, 4*nplus+2)}


def radius_centi(k):
    """Largest integer r with (1+(r/100)/1.17)^3 <= k."""
    lo, hi = 0, 1
    while (117+hi)**3 <= k*117**3:
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        r = (lo+hi)//2
        if (117+r)**3 <= k*117**3:
            lo = r
        else:
            hi = r
    return lo


def centre_probability(D):
    return F(1, 2*(4*D+1)**3)


def diamond_tables(drop=3):
    """Explicit abbreviated lists in K5.

    A slot (z,i) joins A_z to B_(z-f_i).  Default output is (25,49).
    """
    f = tuple(tuple(int(j == i) for j in range(1, 4)) for i in range(4))
    neg = {((tuple(a+b-1 for a, b in zip(f[i], f[j]))), v)
           for i, j in combinations(range(4), 2) for v in range(4)}
    neg |= {(tuple(2*a-1 for a in f[i]), i) for i in range(4)}
    pos = {(tuple(1-a for a in x[1:]), i)
           for x in product(range(3), repeat=4) if sum(x) == 3
           for i in range(4) if x[i] < 2}
    if drop not in (0, 3):
        raise ValueError("Use drop=3 for the chosen packet or 0 for all contacts")
    return tuple(sorted(neg)[:28-drop]), tuple(sorted(pos)[:52-drop])


def coefficient(n, k, i):
    """Integer signed increment in K7, per specified nonzero subset."""
    if not (0 <= i <= n and 2 <= k < n):
        raise ValueError("need 0<=i<=n and 2<=k<n")
    if i == n:
        return 1
    if i > k:
        return 0
    return (-1)**(k+1-i)*comb(n-i-1, k-i)


def strip_packets(L):
    """Selected rows (level, pure row, y_min, y_max), inclusive.

    Each interval is a list of direction-0 slots at x=i*P.
    Original A_z slot has z=(level-y-x,y,x). Phase is set to P at x=0.
    """
    P = 90*L
    s = P-1
    tables = []
    for sign in (-1, 1):
        heights = (next(tight_negative(s)) if sign == -1
                   else positive_heights(s, strict=True))
        a, b = heights
        rows = []
        for i, z in sorted(set(a) | {(j, h-1) for j, h in b}):
            length = (max if sign == -1 else min)(
                a.get((i, z), 0), b.get((i, z+1), 0))
            if length == 0:
                continue
            c = z-i*P
            c += (c-length+1) % 2
            y = (c-length+1)//2
            rows.append((z, i, y, y+length-1))
        size = sum(y1-y0+1 for _, _, y0, y1 in rows)
        if sign == 1 and size == redundant(s)+1:
            z, i, y0, y1 = rows[-1]
            assert y0 < y1
            rows[-1] = (z, i, y0, y1-1)
            size -= 1
        assert size == (minus(s) if sign == -1 else redundant(s))
        tables.append(tuple(rows))
    return tuple(tables)


def packet_widths(L):
    """Coordinate spans in the coarse grid (level, pure row, y=z2)."""
    out = []
    for rows in strip_packets(L):
        h, i, y0, y1 = zip(*rows)
        out.append((max(h)-min(h), max(i)-min(i), max(y1)-min(y0)))
    return tuple(max(x) for x in zip(*out))


def selector_rate(widths):
    return F(1, 2*prod(2*w+1 for w in widths))


def strip_ball_bound(R, L=1):
    """Conservative upper bound on slot count from any single packet."""
    r, d = R+8, 611*L
    def bound(m):
        z = F(12*r*r-(m*m-1)*d*d, 12)
        u = F(20*m*100, 749)**2*z
        return 10*m+isqrt(u.numerator//u.denominator)
    return max(bound(m) for m in range(1, min(9, 1+2*r//d)+1))


def probabilities(h, mu):
    h, mu = F(h), F(mu)
    if not 0 < h < F(1, 2) or abs(mu) > 2*h:
        raise ValueError("parameters outside the ternary probability simplex")
    return {-1: h-mu/2, 0: 1-2*h, 1: h+mu/2}


def packet_probability(code, sign, k, h, mu, intensity):
    """Exact probability of one ternary word, for small finite checks."""
    if sign not in (-1, 1) or not 0 <= intensity <= F(7, 8):
        raise ValueError("invalid sign or intensity")
    p = probabilities(h, mu)
    n, i = len(code), code.count(sign)
    base = prod(p[y] for y in code)
    if -sign in code:
        return base
    delta = F(intensity)*p[sign]**k*p[0]**(n-k)
    return base+coefficient(n, k, i)*delta


def target_count_mass(n, k, i, p, p0, intensity):
    """Unconditional mass of i target signs and n-i zeros, no opposite sign.

    To sample without enumerating ternary words one can first generate
    independent opposite-sign indicators. If any indicator is one, retain
    the original conditional product law. Otherwise sample i with weights
    returned here and take a uniform i-subset. The sum of the weights is
    (p+p0)^n.
    """
    p, p0, intensity = map(F, (p, p0, intensity))
    return comb(n, i)*(p**i*p0**(n-i)
                       +coefficient(n, k, i)*intensity*p**k*p0**(n-k))


def mother_probability(code, groups, sign, k, h, mu, intensity):
    """Section 9.2, direct expansion for small examples only.

    The T sets may intersect in fewer than k positions. Terms with any
    nonzero mark outside T receive no signed correction from T.
    """
    p = probabilities(h, mu)
    base = prod(p[y] for y in code)
    if -sign in code:
        return base
    target = {j for j, y in enumerate(code) if y == sign}
    delta = F(intensity)*p[sign]**k*p[0]**(len(code)-k)
    return base+delta*sum(coefficient(len(t), k, len(target))
                          for t in groups if target <= t)


def hierarchy_plan(nu, a, r, K, xi=None, J=None, radius=0):
    """Finite symbolic constants for K21-K26 at k=r.

    To avoid constructing astronomically large integers we specify c and
    D1 only. The final side is determined by
    (2 M_J)^2 = (2 c)^(3^J-1) D1^(2*3^J).
    The radius input is a maximum *coarse diameter* to exceed.
    """
    if min(nu, a, K) < 1 or r < 2 or radius < 0:
        raise ValueError("invalid base parameters")
    if xi is None:
        xi = 64*K
    if J is None:
        J = 32*xi
    if not (xi > 32*K and 7*(J-1) > 128*xi):
        raise ValueError("need xi>32K and 7(J-1)/128>xi")
    c0 = 200*nu+2*a
    return {"k": r, "sufficient": r+1, "xi": xi, "J": J,
            "coarse_D1": max(4*(r+6)+5, radius+1),
            "C0": c0, "factor_c": 8*(c0+r+1),
            "xi_lower": F(7*(J-1), 128),
            "mu_H_leading": F(-32*K-xi, 32*a),
            "mu_S_leading": F(-32*K+xi, 32*a)}


def three_plans():
    return {"diamond": hierarchy_plan(2, 4, 25, 6552),
            "consecutive_T": hierarchy_plan(1306, 265, 255, 8666),
            "strip90": hierarchy_plan(180, 1, 54445, 18, 1024, 32768)}


def composition(g, a, mu):
    return F(g)/(5*g-a*F(mu))


def matched_pressures(g, a, b0, theta, h, k, u):
    """K12-K14, inside the calibrated central interval only."""
    if abs(u) > F(1, 16):
        raise ValueError("outside central interval")
    scale = theta*F(h)**k
    mu = scale*u/a
    N = 5*g-a*mu
    Pi = scale/2
    return ((b0+Pi-a*mu)/N, (b0+Pi)/N, (Pi-max(0, a*mu))/N)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, nargs="+", default=[2, 24, 54444, 54445])
    parser.add_argument("--diamond", action="store_true")
    parser.add_argument("--hierarchy", action="store_true")
    parser.add_argument("--strip-packets", type=int, metavar="L")
    args = parser.parse_args()
    print("sampling_positivity_only does not specify the small-h range in the threshold theorem")
    for k in args.k:
        info = design(k)
        print(" ".join(f"{key}={value}" for key, value in info.items()))
    if args.hierarchy:
        for name, info in three_plans().items():
            print(name, " ".join(f"{key}={value}" for key, value in info.items()))
    if args.diamond:
        for name, slots in zip(("minus", "plus"), diamond_tables()):
            print(f"{name} n={len(slots)}")
            for z, d in slots:
                print(*z, d)
    if args.strip_packets:
        for name, table in zip(("minus", "plus"), strip_packets(args.strip_packets)):
            print(f"{name} rows={len(table)}")
            for row in table:
                print(*row)
