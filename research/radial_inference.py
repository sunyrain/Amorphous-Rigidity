"""Theorem 78. Stable recovery and sharp indistinguishability of radial counts.

Independent distance uncertainty, known chemistry and geometry. Units inside
ge_distances are micro-Angstroms. No diffraction or instrument model is assumed.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, sqrt
if __package__:
    from . import substitution_law as law
else:
    import substitution_law as law

U = 10**6
R = 6300000
LIMIT = R+60000
CUTOFFS = (5006142, 3710570, 3208520, 5511525, 3535919, 3022560, 5668009)


@lru_cache(None)
def peaks():
    """Return (squared distance, variable label) for all relevant pairs."""
    pairs = list(law.ge_distances(law.read_geometry()))
    assert min(x for x, i, j in pairs if i >= 0) > LIMIT**2
    return sorted((x, j) for x, i, j in pairs if x <= LIMIT**2)


def counts(r):
    hist = [0]*9
    for v, label in peaks():
        if v <= r*r:
            hist[label+1] += 1
    return tuple(hist)


def wider(lo, hi, width):
    """Decide sqrt(hi) - sqrt(lo) > width by integer comparisons."""
    v = hi-lo-width**2
    return v > 0 and v*v > 4*lo*width**2


def gaps():
    # Gaps of width >46000 (=0.046 A) suffice to certify the three cutoffs.
    # Ties at the same distance need not be grouped, as their gaps vanish.
    p = peaks()
    assert (R-22000)**2 < max(v for v, j in p if v <= R**2) <= R**2
    assert min(v for v, j in p if v >= R**2) < (R+22000)**2
    out = []
    for (lo, _), (hi, _) in zip(p, p[1:]):
        if hi > (R+22000)**2 or not wider(lo, hi, 46000):
            continue
        # Enclose the gap by an integer interval of width two (micro-A).
        l, h = isqrt(lo), isqrt(hi)
        lower, upper = h-l-1, h-l+1
        r = (l+h+1)//2
        out.append((lower, upper, r, lo, hi))
    out.sort(reverse=True)
    assert len(out) == 7
    assert all(x[0] > y[1] for x, y in zip(out, out[1:]))
    for r, (_, _, _, lo, hi) in zip(CUTOFFS, out):
        assert lo < r*r < hi
    return out


def rows():
    return [(1,)*8]+[counts(r)[1:] for r in CUTOFFS]


def solve(table, rhs):
    m = [[F(y) for y in row]+[F(b)] for row, b in zip(table, rhs)]
    det = F(1)
    for k in range(len(m)):
        i = next(i for i in range(k, len(m)) if m[i][k])
        if i != k:
            m[k], m[i] = m[i], m[k]
            det = -det
        t = m[k][k]
        det *= t
        m[k] = [v/t for v in m[k]]
        for i, row in enumerate(m):
            if i != k and row[k]:
                m[i] = [a-row[k]*b for a, b in zip(row, m[k])]
    return det, tuple(row[-1] for row in m)


def symbol(s, weights):
    """Ge cumulative readings at the protected cutoffs, baseline subtracted."""
    assert sum(weights) == s
    return [law.dot(row, weights) for row in rows()]


def recover_p(m, uniform_inner=False):
    s, y, a, b, _, _, f, _ = map(F, m)
    return (5*y-27*s)/24 if uniform_inner else (-s+y-2*a+4*b-4*f)/10


def atomic_weights(rates):
    """Rational pair masses. The finite cap sees no double-variable pairs."""
    return [(x, F(1) if i == -1 else F(rates[i])) for x, i in peaks()]


def matched_intervals(first, second):
    """Left-to-right transport in mass coordinates. Include the unseen tail."""
    a = atomic_weights(first)
    b = atomic_weights(second)
    i = j = 0
    x = y = F(0)
    inf = (R+2*U)**2
    while i < len(a) or j < len(b) or x or y:
        if not x:
            if i < len(a):
                u, x = a[i]
                i += 1
            else:
                u = inf
        if not y:
            if j < len(b):
                v, y = b[j]
                j += 1
            else:
                v = inf
        if u == v == inf:
            break
        if not x and u != inf or not y and v != inf:
            continue
        t = y if u == inf else x if v == inf else min(x, y)
        yield u, v, t
        if u != inf:
            x -= t
        if v != inf:
            y -= t


def compatible(first, second, delta):
    """Can both true spectra yield the same readout in [0,R]? Integer delta."""
    assert 0 <= delta <= LIMIT-R
    for i, j, _ in matched_intervals(first, second):
        lo, hi = sorted((i, j))
        if lo > (R-delta)**2:
            continue  # both can be left unseen
        if wider(lo, hi, 2*delta):
            return False
    return True


def fixed_gap():
    a = [law.A]*3+[law.B]*5
    b = law.paired(a)
    m = list(matched_intervals(a, b))
    longest = max(((sqrt(hi)-sqrt(lo))/2, lo, hi) for u, v, _ in m
                  for lo, hi in [sorted((u, v))] if lo <= (R-45480)**2)
    _, lo, hi = longest
    # The following three integer statements make the ordering exact.
    assert lo <= (R-45483)**2
    assert wider(lo, hi, 90964) and not wider(lo, hi, 90965)
    assert all(l > (R-45482)**2 or (l, h) == (lo, hi) or not wider(l, h, 90964)
               for u, v, _ in m for l, h in [sorted((u, v))])
    return (lo, hi)


if __name__ == "__main__":
    for r, (_, _, _, lo, hi) in zip(CUTOFFS, gaps()):
        print(r, counts(r), lo, hi, f"{(sqrt(hi)-sqrt(lo))/(2*U):.10f}")
    print("matrix determinant", solve(rows(), [0]*8)[0])
    l, h = fixed_gap()
    print("specific comparison", l, h, (sqrt(h)-sqrt(l))/(2*U))
