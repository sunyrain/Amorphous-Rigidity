"""Conditional elastic diagnostics from six pairs in Gueguen et al. (2011).

DOI 10.1103/PhysRevB.84.064201 (PRB 84, 064201).
Data from Tables I (T/Tg of 0.930) and II (room temperature), authors'
manuscript revised Dec 22, available via CORE record 48224226.  Units GPa.
These are resonance data, not measurements of the ideal strong network.
Run with python3 -B research/elastic_diagnostics.py.
"""
from decimal import Decimal
from fractions import Fraction as Q

PAIRS = [
    ("GeSe4", "RT", "14.73", "5.73", "0.286"),
    ("GeSe3", "RT", "16.1", "6.26", "0.281"),
    ("Ge3Se7", "RT", "17.9", "7.08", "0.264"),
    ("GeSe4", "0.93", "12.45", "5.06", None),
    ("GeSe3", "0.93", "14.07", "5.60", None),
    ("Ge3Se7", "0.93", "16.40", "6.51", None),
]


def half_step(s):
    return Q(Decimal(1).scaleb(Decimal(s).as_tuple().exponent))/2


def ratio_bounds(y_text, g_text, extra=Q(0)):
    """Rounding of the displayed numbers and two-sided relative allowance."""
    y, g = Q(y_text), Q(g_text)
    a, b = half_step(y_text), half_step(g_text)
    assert 0 <= extra < 1 and y > a and g > b
    return ((y-a)*(1-extra)/((g+b)*(1+extra)),
            (y+a)*(1+extra)/((g-b)*(1-extra)))


def fractions(lo, hi):
    """Fractions of K and G that must be outside the Cauchy part."""
    if not 0 < lo <= hi < 3:
        raise ValueError("must have 0 < Y/G < 3")
    return max(Q(0), 1-5*(3-lo)/lo), max(Q(0), 1-hi/(5*(3-hi)))


def equal_allowance(r):
    """Smallest symmetric relative changes of each reported modulus to allow 2.5."""
    return abs(2*r-5)/(2*r+5)


def assess(row, extra=Q(0)):
    name, t, y, g, poisson = row
    r = Q(y)/Q(g)
    lo, hi = ratio_bounds(y, g, extra)
    kmin, gmin = fractions(r, r)
    kr, gr = fractions(lo, hi)
    ok = None
    if poisson is not None:
        v, h = Q(poisson), half_step(poisson)
        ok = (v-h <= hi/2-1 and v+h >= lo/2-1)
    return dict(name=name, t=t, ratio=r, poisson=r/2-1, bulk=Q(g)*r/(3*(3-r)),
                Kmin=kmin, Gmin=gmin, allowed=equal_allowance(r), lo=lo, hi=hi,
                Krobust=kr, Grobust=gr, poisson_consistent=ok)


def main():
    for extra in (Q(0), Q(1, 200), Q(1, 100), Q(3, 200)):
        print(f"\nRounded entries plus {float(extra):.2%} allowance per modulus")
        print("sample    T     Y/G       nu      K/GPa    Kmin    Gmin   eta*   "
              "Kworst  Gworst   nu_OK")
        for row in PAIRS:
            a = assess(row, extra)
            print("{name:8s} {t:4s}  ".format(**a), end="")
            print(" ".join(f"{float(a[k]):8.5f}" for k in ('ratio', 'poisson', 'bulk')), end="")
            print(" ".join(f"{float(a[k]):7.2%}" for k in
                           ('Kmin', 'Gmin', 'allowed', 'Krobust', 'Grobust')),
                  a['poisson_consistent'])


if __name__ == "__main__":
    main()
