"""GeSe4 graph calibrations. Only integer arithmetic and fractions.

Lengths in each row are ordered by the diamond directions 0,1,2,3. Rows
are repeated in planes of fixed z3. D dimers occupy the first D planes.
The tables are at exactly x=1/5. The critical compositions follow
from chain counts and the separate graph arguments in the manuscript.
"""
from collections import Counter
from fractions import Fraction as F

if __package__:
    from . import chemical_external_check as ex
else:
    import chemical_external_check as ex

# (dimer count, number of planes of each type). The balanced and scanned
# laws below are derived from these centre tables with no transition input.
TABLES = {
    'F': (6, {'6111': 4, '5211': 8, '4211': 4, '3221': 4, '3311': 1}),
    'NL': (60, {'6111': 84, '5111': 168, '4411': 18}),
    'N-': (60, {'6111': 111, '5111': 141, '5211': 9, '3311': 9}),
    'N+': (60, {'6111': 136, '5111': 100, '4111': 16, '4211': 9, '3311': 9}),
    'H0': (96, {'6111': 389, '5111': 400, '4211': 42, '4111': 158,
                '3311': 150, '2111': 13}),
    'H1': (96, {'6111': 564, '5111': 400, '1221': 184, '2221': 4}),
}

# Complete one unclassified Se as a single bridge. The original FPMD values
# are working points, not exact integer counts from the author's trajectory.
REFERENCE = (1-sum(ex.SIGMA.values()), *(ex.SIGMA[l] for l in range(2,7)))


def planes(name):
    D, table = TABLES[name]
    return [(tuple(map(int, tag)), j < D) for j, tag in enumerate(
        tag for tag, count in table.items() for _ in range(count))]


def neutral(row):
    """Length on edge 0 for a balanced four-arm sum. Preserve all long tails."""
    a, b, c, d = row
    if row == (4,4,1,1):
        return 3
    return a if a >= 6 else 8-b-c-d


def path(row, name, t):
    """Return (direction-0 length, probability) pairs at t in [-2,2].

    Negative t means more Se than the balanced point, positive t means less.
    The observed comparison point is -1 for F,N- and +1 for the H and N+ tables.
    The opposite side only needs |t|<=1. No other length is changed.
    """
    low = name in ('F', 'N-')
    t = F(t)
    if (low and not -2 <= t <= 1) or (not low and not -1 <= t <= 2):
        raise ValueError("parameter outside this composition path")
    a = row[0]
    tag = ''.join(map(str,row))
    c = neutral(row)
    if -1 <= t <= 1:
        endpoint = a
        if (t > 0 and low) or (t < 0 and not low):
            # A permanent positive vertical passage at 3311 or 3221.
            endpoint = c + (1 if t < 0 else -1) if c == 3 else c
        return ((c, 1-abs(t)), (endpoint, abs(t)))
    if low:
        return ((a, 2+t), (4 if tag == '3311' else a, -1-t))
    return ((a, 2-t), (4 if tag == '5111' else a, t-1))


def local_profiles(row, name, t, extra=False):
    """All possible arms at one A or B, with their probabilities.

    In NL the 0 and 1 directions are changed independently. They have the
    same distribution at A and B, not necessarily the same realisation.
    """
    if t is None:
        return ((row,F(1)),)
    if name != 'NL':
        return tuple(((a,*row[1:]),p) for a,p in path(row,name,t))
    t = F(t)
    if not -2 <= t <= 1:
        raise ValueError("parameter outside NL path")
    if row != (4,4,1,1):
        return ((row,F(1)),)
    if t < -1:
        return ((row,2+t), ((5 if extra else 4,4,1,1),-1-t))
    if t >= 0:
        return (((3,3,1,1),1-t), ((2,3,1,1),t))
    choices = ((3,1+t),(4,-t))
    return tuple(((a,b,1,1),p*q) for a,p in choices for b,q in choices)


def groups(name):
    for tag,count in TABLES[name][1].items():
        row = tuple(map(int,tag))
        if name == 'NL' and tag=='4411':
            yield row,count//2,True
            yield row,count//2,False
        else:
            yield row,count,False


def sample(name, t=None):
    D, table = TABLES[name]
    plane_count = sum(table.values())
    G = 2*plane_count+D
    n = Counter({1: F(2*D)})
    ds = Counter()
    for row,count,extra in groups(name):
        for links,p in local_profiles(row, name, t, extra):
            if not p:
                continue
            ds[8-sum(min(5,l) for l in links)] += count*p
            for l in links:
                n[l] += count*p
    out = ex.classes(n)
    S, T = out['S'], out['U']*out['S']
    N = G+S
    phi = 2*D/S
    q, c = out['q'], (n[1]-2*D)/S
    sigma = tuple(l*n[l]/S for l in range(1,7))
    drift = 4*G-S+T-2*D
    out.update(D=D, G=G, N=N, T=T, x=G/N, n=n, ds=ds, sigma=sigma, phi=phi,
               c=c, M=1-q-c, gap=out['U']-phi, Delta=drift/N,
               f=(T+max(-drift,0))/N, s=(2*D+max(drift,0))/N,
               x_star=G/(5*G+T-2*D), tv=sum(abs(x-y) for x,y in zip(sigma,REFERENCE))/2)
    return out


def star_bound(c, sigma5, tail=0):
    """Lower bound on U-phi for a common sign of the cell defects."""
    v = 5*c/3-F(1,2)-sigma5/5+tail
    return v/2 if v>0 else v


def tv_bound(q, L):
    """Sharp when the required transfer is available exclusively from bin 2."""
    return (q-REFERENCE[0])*F(2*(L-1), L-2)


def extreme(L, family):
    """Rational plane counts per 9600 Se at x=1/5. Multiply to clear denominators.

    V is the nearest point in the three-group NMR sensitivity region.
    H0 keeps q=0.36, phi=0.02. H1 maximises the Se2 mass at fixed
    q=0.36, phi=0.02 and Se5 mass 5/24. Cap L need not be six.
    """
    if not isinstance(L, int) or L < 6 or family not in ('V','H0','H1'):
        raise ValueError("expected an integer L >= 6 and V, H0 or H1")
    rows = Counter({(5,1,1,1): 400})
    J = 0 if family == 'V' else 96
    if family == 'H1':
        a = F(2256,L-2)
        if L == 6:
            rows[(1,2,2,1)] = 184
            rows[(2,2,2,1)] = 4
        else:
            rows[(1,2,2,1)] = 192
            rows[(2,1,1,1)] = 560-a
    else:
        u = 612 if family == 'V' else 756
        a = F(u,L-2)
        rows[(6,1,1,1)] = 200
        rows[(3,3,1,1)] = 150
        rows[(4,2,1,1)] = w = 750+J//2-u
        rows[(4,1,1,1)] = 200-w
        rows[(2,1,1,1)] = 250-J//2-a
    rows[(L,1,1,1)] += a
    n = Counter({1: 2*J})
    for row,count in rows.items():
        for l in row:
            n[l] += count
    x = ex.classes(n)
    S = x['S']
    sigma = {l:F(l*count,S) for l,count in n.items()}
    ref = dict(enumerate(REFERENCE,1))
    distance = sum(abs(sigma.get(l,0)-ref.get(l,0))
                   for l in set(sigma)|set(ref))/2
    x.update(J=J, planes=rows, n=n, sigma=sigma, tv=distance, phi=F(2*J,S),
             x_star=F(2400,12000+S*x['U']-2*J))
    return x


def empirical_checks():
    for name in TABLES:
        row = sample(name)
        assert row['x'] == F(1,5)
        assert row['q'] == row['sigma'][0]
        assert row['Delta'] == F(4,5)*row['gap']
        assert row['x_star'] == sample(name,0)['x']
        assert row['f'] == row['s']
        triad = tuple(row[k] for k in ('q','c','M'))
        inside = all(abs(v-w)<=ex.WIDTH for v,w in zip(triad,ex.NMR))
        assert inside == (name!='F')
        print(name,'G,Se,D,T', *(int(row[k]) for k in ('G','S','D','T')))
        print('n', *(int(row['n'][l]) for l in range(1,7)))
        print('q,c,M,phi', *(float(row[k]) for k in ('q','c','M','phi')))
        print('U-phi',row['gap'],'onset',row['x_star'],float(row['x_star']),
              'TV',float(row['tv']))


if __name__ == '__main__':
    empirical_checks()
    for cap in (6,7,12):
        print('L',cap,'TV min V,H0 and max H1 Se2',
              *(float(extreme(cap,s)['tv']) for s in ('V','H0')),
              float(extreme(cap,'H1')['sigma'][2]))
