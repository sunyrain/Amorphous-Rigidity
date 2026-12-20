"""Chemical reality checks.  All tests use rational arithmetic except optional PDF reads.

NMR rows are read from open circles in Micoulaut et al. PRB 88 054203,
Fig. 15 b,c, not from a raw archive. The third entry is by complement.
The optical inputs are envelopes for Bhosle et al. Fig. 8 at 20 and 33.33%.
No shear or stiffness datum enters here.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

# Input and TV distances in percentage points. q, m, a sum to 100.
OBS = {5: (87, 9, 4), 10: (62, 17, 21), 13: (49, 20, 31),
       17: (46, 21, 33), 20: (33, 24, 43), 23: (30, 23, 47)}
# q (Se-Se-Se centers), phi (edge-sharing Se), per Se, in units of 1.
RECIPES = {'90L limit': (F(307, 800), F(1, 20)),
           'F': (F(9, 32), F(1, 16))}
HASH_MIC = '5f98c852faa0ab55c1f169863ccd1ae8d3c4d98fa535ad9a41d381eb87509913'
HASH_BHO = '2a256f9f1bf8fed1fbb33fd365a7a723c43796a6446d6bda10a1954b39d7d04a'


def norm(v, total=100):
    return tuple(F(total)*a/sum(v) for a in v)


def tv_pp(a, b):
    return sum(abs(i-j) for i, j in zip(a, b))*F(1, 2)


def reading_limits(q, phi, theta=0, gain=F(5, 4)):
    """Three necessary lower bounds in pp, one-sided ES reassignment."""
    a = q-theta*phi
    b = 1-q-a
    slope = gain*a/b
    return (100*q-33, (43*q-33*a)/(a+q), (43-24*slope)/(1+slope))


def gain_witness(q, phi, theta=0):
    """Sharp witnesses for the two recipes and theta=0 or 1.

    Only the gain inequalities are imposed. This does not fit a recovery curve.
    """
    bounds = reading_limits(q, phi, theta)
    d = max(bounds)
    a = q-theta*phi
    v = q, 1-q-a, a
    p = (norm(v), (33+d, F(24), 43-d), (F(33), 24+d, 43-d))[bounds.index(d)]
    u, w, y = (o/t for o, t in zip(p, v))
    assert u >= max(w, y) and y <= F(5, 4)*w and tv_pp(p, OBS[20]) == d
    return d, p, (u/w, F(1), y/w)


def single_q(d, gain=F(5, 4)):
    """Necessary 20% interval, d measured in pp."""
    if not 5 <= d < 43:
        raise ValueError('require 5 <= d < 43')
    a = F(43)-d
    return a/(2*a+gain*(100-2*a)), min(F(1, 2), F(33+d, 100))


def ge_per_se(x):
    return F(4*x, 100-x)


def chemistry_shift(x, delta_x=0):
    """Minimum non-recovery error if Se-Se-Se has the largest response, x<20."""
    q, m, a = OBS[x]
    return max(0, (2*a+m-100*ge_per_se(x+delta_x))*F(1, 2))


def transferred(d, dx=0):
    """13% and 23% bounding lines. d and dx are in pp, r,s inverse gains."""
    d, dx = F(d), F(dx)
    x, y = 13+dx, 23-dx
    a, b, c = (200-6*x)*(31-d), (100-5*x)*20, 4*x*(49+d)
    e, f, h = (200-6*y)*(47+d), (5*y-100)*23, 4*y*(30-d)
    r, s = (c*f+h*b)/(a*f+e*b), (c*e-h*a)/(a*f+e*b)
    return r, s, (d+24)/(76-d)*s*(1+1/r)


def exclusion(d, dx=0, k=None):
    """Strict positive return proves exclusion at d for all positive gains.

    k=m/q fixed at 20%, or None for an unrestricted center (5% test).
    """
    r, s, kmax = transferred(d, dx)
    if k is not None:
        return k-kmax
    x = 5-dx
    return 4*x*(87-d)-(200-6*x)*(4+d)*r-(100-5*x)*9*s


def coefs(x, r, s):
    return -4*x, (100-5*x)*s, (200-6*x)*r


def project_row(x, obs, r, s):
    """Move probability from one extreme to the other to meet stoichiometry."""
    w = coefs(x, r, s)
    v = list(map(F, obs))
    signed = sum(a*b for a, b in zip(v, w))
    low, high = min(range(3), key=w.__getitem__), max(range(3), key=w.__getitem__)
    move = signed/(w[high]-w[low])
    v[low] += move
    v[high] -= move
    if min(v) < 0:
        raise ValueError('single-transfer formula not applicable for this row')
    return tuple(v)


def feasible_witness(d, dx=0, k=None):
    """Primal certificate: corrected intensities and actual fractions in pp."""
    r, s, _ = transferred(d, dx)
    assert min(r, s) > 0
    out = {}
    for x, obs in OBS.items():
        xx = F(x)+{5: -dx, 13: dx, 23: -dx}.get(x, 0)
        if x == 20 and k is not None:
            v = norm([1, k/s, 1/r])
        else:
            v = project_row(xx, obs, r, s)
        z = norm([v[0], s*v[1], r*v[2]])
        assert min(v) >= 0 and tv_pp(obs, v) <= d
        assert z[1]+2*z[2] == 100*ge_per_se(xx)
        out[x] = xx, v, z
    return out


def bracket(dx=0, k=None, digits=6):
    """Adjacent decimal lower-exclusion/upper-witness certificates in pp."""
    unit = 10**digits
    lo, hi = 0, (83*unit)//10
    while hi-lo > 1:
        j = (lo+hi)//2
        if exclusion(F(j, unit), dx, k) > 0:
            lo = j
        else:
            hi = j
    a, b = F(lo, unit), F(hi, unit)
    assert exclusion(a, dx, k) > 0
    feasible_witness(b, dx, k)
    return a, b


def chain_bound(error=F(1, 200)):
    """Upper bound q if 2...6 are all true subsets of whole chains."""
    return F(1, 2)-sum((F(n, 96)-error)/j
                       for j, n in enumerate((20, 9, 8, 20, 12), 2))


def exchange(V, t):
    """Move chain lengths at fixed graph and fixed one-bridge assignments."""
    return (307*V+95, 4*V-190+t, 95, 0, 49*V-4*t, 40*V+3*t)


def raman_bound(bad_se=0, missed_pairs=0):
    """Upper bound on (phi/c)*(rho20/rho33) for bridge counting, units of 1."""
    phi33 = (F(39, 100)+missed_pairs)/2
    return F(20, 35)*phi33/(F(3, 4)-bad_se-phi33)


def _pdf(path, expected, page):
    import pymupdf
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError('PDF version differs, check drawing indices manually')
    with pymupdf.open(stream=data, filetype='pdf') as doc:
        return doc[page-1].get_drawings()


def read_nmr(path):
    """Raw paper points in percentage units, no normalization to stoichiometry."""
    dr = _pdf(path, HASH_MIC, 13)
    def center(i):
        r = dr[i]['rect']
        return (r.x0+r.x1)/2, (r.y0+r.y1)/2
    out = []
    for i in range(102, 108):  # the two rows of open circles
        x, y = center(i)
        x2, z = center(i+74)
        assert abs(x-x2) < 0.01
        out.append(((x-90.183)*20/(197.296-90.183),
                    (287.732-y)*100/(287.732-194.019),
                    (397.063-z)*60/(397.063-315.564)))
    assert [(round(x),round(q),round(m)) for x,q,m in out] == [
        (x, q, m) for x, (q, m, _) in OBS.items()]
    return out


def read_raman(path):
    dr = _pdf(path, HASH_BHO, 8)
    def center(i, j):
        arcs = [e for e in dr[i]['items'] if e[0]=='c'][4*j:4*j+4]
        points = [a[h] for a in arcs for h in (1,4)]
        return tuple((max(c)+min(c))/2 for c in zip(*points))
    out = []
    for j, x in ((4,20), (20,33.33)):
        xa, ya = center(128, j)
        xb, yb = center(159, j)
        xd, yd = center(50, j)
        assert max(abs(v-x) for v in ((xa-142.67)/3.446,
                   (xb-300.32)/3.453,10+(xd-309.22)/4.466)) < .12
        a = (216.85-ya)*16/(216.85-111.79)
        b = (216.85-yb)*6/(216.85-133.14)
        rd = .2+(344.70-yd)*.15/(344.70-271.88)
        out.append((x, a, b, b/a, rd))
    return out


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--mic', type=Path)
    parser.add_argument('--bhosle', type=Path)
    args = parser.parse_args()
    if args.mic:
        print('NMR x, q, m', read_nmr(args.mic))
    if args.bhosle:
        print('Raman x, a, b, b/a, d', read_raman(args.bhosle))
    for name, (q, phi) in RECIPES.items():
        for theta in (0, 1):
            d, _, gains = gain_witness(q, phi, theta)
            print(name, 'theta', theta, 'minimum TV pp', float(d),
                  'relative gains', tuple(map(float, gains)))
    print('6pp single q', tuple(map(float, single_q(6))))
    for dx in [F(0), F(1, 2)]:
        print('dx', dx, '13% minimal pp', float(chemistry_shift(13, dx)))
        for k in (None, F(186,307), F(14,9)):
            print(' k', k, 'TV pp bracket', tuple(map(float, bracket(dx, k))))
        print(' 6pp minimum q', float(1/(2+transferred(6, dx)[2])))
    print('2...6 upper q', chain_bound(), float(chain_bound()))
    print('Raman upper phi/c times rho20/rho33', raman_bound())
