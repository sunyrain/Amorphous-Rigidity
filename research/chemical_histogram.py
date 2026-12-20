"""A-root bond length histograms, conditional on the measurement model.

Counts are readouts, not percentages. Bins have integer indices with
missing entries equal to zero. All length inputs use a common unit.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, erf, erfc, expm1, pi, sqrt

SIGNS = tuple((-1)**(bin(j).count('1')) for j in range(128))


def validate(counts, atoms):
    if any(type(i) is not int or type(n) is not int or n < 0
           for i, n in counts.items()):
        raise ValueError('use integer bins and nonnegative integer counts')
    m = sum(counts.values())
    if not (atoms > 0 and 0 <= m <= 2*atoms and m % 2 == 0):
        raise ValueError('expected two readouts per marked Se')
    return m


def contrast(counts):
    sums = defaultdict(int)
    for i, n in counts.items():
        b, j = divmod(i, 128)
        sums[b] += SIGNS[j]*n
    return dict(sums)


def estimate(counts, atoms):
    """H3: no independent instrument error. Returns clipped fraction."""
    m = validate(counts, atoms)
    squares = sorted(v*v for v in contrast(counts).values())
    t = sum(squares[:-3])
    return F(min(m, max(t-m, 0)), 2*atoms)


def bound(counts, atoms, h, r):
    """Observable conservative envelope of H4 using W <= 2M."""
    m = validate(counts, atoms)
    if not (h > 0 and r > 0):
        raise ValueError('need h, r > 0')
    q = min(1, 192*h/r)
    return min(m/(2*atoms), (4*sqrt(3*q)*m+sqrt(81*q*m*m+6*m))/atoms)


def width(h, tau):
    if h <= 0 or tau < 0:
        raise ValueError('need h > 0 and tau >= 0')
    return max(1, ceil(72*tau/h))*h

def aggregate(counts, bins):
    out = defaultdict(int)
    if type(bins) is not int or bins < 1:
        raise ValueError('bins must be a positive integer')
    for i, n in counts.items():
        out[i//bins] += n
    return dict(out)


def calibrated(counts, atoms, probability, collision, repeat):
    """H6 at coarsened width. Supply p(i), sum p(i)^2 and repeat rate."""
    m = validate(counts, atoms)
    s = repeat-collision
    if not (0 <= collision < repeat <= 1):
        raise ValueError('need collision < repeat')
    q = sum(n*n-2*m*n*probability(i) for i, n in counts.items())
    q += m*m*collision
    return min(m/(2*atoms), max(0, (q-m*(1-collision))/(2*s*atoms)))


def calibrated_bound(counts, atoms, b, r, tau, s):
    m = validate(counts, atoms)
    if not (0 < b <= r/6 and 0 <= 72*tau <= b and s >= 0.5):
        raise ValueError('outside H6 conditions')
    q = min(1, 1.5*b/r)
    return min(m/(2*atoms), (sqrt(96*m)+2*m*sqrt(216*q))/(2*s*atoms))


def gaussian_lower(r, tau):
    """H7 for equal counts and equal priors. May underflow for tiny tau."""
    if r <= 0 or tau <= 0:
        raise ValueError('need r and tau positive')
    return 0.5*erfc(sqrt(60)*r/tau)


def probability_mass(lower, upper, l0, radius):
    """Exact H5 mass for rational inputs and a finite interval."""
    lo, hi, L, r = map(F, (lower, upper, l0, radius))
    if not (lo <= hi and L > 6*r > 0):
        raise ValueError('expected lower <= upper and l0 > 6r > 0')
    # Integral of s(4r+s)(2r-s)^2.
    def primitive(s):
        return 8*r**3*s**2-4*r**2*s**3+s**5/5
    poly = {0: primitive(2*r), 2: -8*r**3, 3: 4*r**2, 5: F(-1, 5)}
    total = F()
    for sign in (-1, 1):
        def cum(t):
            return sum(v*(L*t**(j+1)/(j+1)+sign*t**(j+2)/(j+2))
                       for j, v in poly.items())
        a, b = sorted((sign*(lo-L), sign*(hi-L)))
        a, b = max(a, F()), min(b, 2*r)
        if a < b:
            total += cum(b)-cum(a)
    return F(3, 32)*total/(L*r**6)


def overlap_profile(t):
    """HA5 same-bin probability averaged over a uniform bin phase."""
    if not (0 <= t <= 2):
        raise ValueError('expect 0 <= t <= 2 for the selected scale')
    if t < 1.e-10:
        return 1-2*t/sqrt(pi)
    return erf(0.5/t)+2*t*expm1(-0.25/(t*t))/sqrt(pi)


def two_width_fit(fine, coarse):
    """Invert the two ideal HA5 statistics on the HA2 rectangle."""
    edge = overlap_profile(1)
    ratio = max(overlap_profile(2)/edge, min(1, fine/max(coarse, edge/6)))
    lo, hi = 0.0, 2.0
    for _ in range(58):
        t = (lo+hi)/2
        if overlap_profile(t)/overlap_profile(t/2) > ratio:
            lo = t
        else:
            hi = t
    t = (lo+hi)/2
    return t, min(1/3, max(1/6, coarse/overlap_profile(t/2)))


def matching_second(l, m, B):
    """HP3 finite sum (exact for rational B), including m == l."""
    if not (isinstance(l, int) and isinstance(m, int)
            and 0 <= m <= l and B >= 1):
        raise ValueError('require l >= m >= 0 and B >= 1')
    term = total = F(1)
    for j in range(m):
        term *= F((m-j)**2, (l-j)**2*(j+1))*(B-1+j)
        total += term
    return total


if __name__ == '__main__':
    # Se counts are per 1000 registered cells.
    for label, n5, n6 in [('H', 63, 530), ('S', 183, 470)]:
        m = 2*n5+4*n6
        print(label, 'M', m, 'W', m+2*n6, 'U', F(n6, 9000))
    print('contrast moments',
          tuple(sum(s*j**k for j, s in enumerate(SIGNS)) for k in range(7)))
    print('H5 mass', probability_mass(0, 3, F(47, 20), F(1, 5000)))
    print('H7 lower bound when tau=10r', gaussian_lower(1, 10))
