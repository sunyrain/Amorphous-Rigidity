"""Ge-Se: interval comparisons of shear moduli and a crossover span bound.

Run python3 -B research/gese_spectra.py. Optional --verify DIR re-extracts all
33 resonance triples from the matching manuscript DIR/highT.pdf via PyMuPDF.
No fitting across experiments or inferred numerical ordinates from master curves.
"""
from fractions import Fraction as Q
from math import isfinite, log, sqrt
from pathlib import Path
import sys

if __package__:
    from .gese_evidence import yun
    from .gese_coupled_modes import ROWS, widen
else:
    from gese_evidence import yun
    from gese_coupled_modes import ROWS, widen

SOURCE = Path(__file__).parent/"data"/"gese_spectra"/"resonance.txt"
Y_X, G_X = (20, 22, 28), (20, 25, 30)
ROOM = tuple(ROWS[x]["RT"][1] for x in G_X)
# Xia (2021) Fig 2-1 panels (e) to (j), text of Secs. 2.3 and 2.4.
# At.% Ge, reference T in degrees C, number of resolved relaxation scales.
# These are not counts of every mathematical root of G'-G''.
RHEO = (("7.5",100,2), ("10",120,1), ("12.5",167,1),
        ("17.5",180,1), ("20",240,1), ("22.5",300,1))


def matched_temperature_rows():
    entries = [line.split() for line in SOURCE.read_text().splitlines()
               if line.strip() and not line.startswith("#")]
    if len(entries) != 33 or len({v[0] for v in entries}) != len(entries):
        raise ValueError("expected 33 complete triples")
    return {t: (a,b,c) for t,a,b,c in entries}


def verify(folder):
    if __package__:
        from .gese_coupled_sources import all_rows
    else:
        from gese_coupled_sources import all_rows
    rows = all_rows(Path(folder))  # checks the SHA-256 first
    data = {t: tuple(rows[x][t][1] for x in G_X)
            for t in set.intersection(*(set(rows[x]) for x in G_X))-{"RT"}}
    if data != matched_temperature_rows():
        raise ValueError("mismatch in Table I")
    if tuple(rows[x]["RT"][1] for x in G_X) != ROOM:
        raise ValueError("mismatch in Table II")


def thermal_box(row, e=Q(), extra=Q()):
    """Independent rounding and relative error e, plus absolute extra GPa."""
    if extra < 0:
        raise ValueError("negative error")
    return tuple((a-extra,b+extra) for a,b in (widen(x,e) for x in row))


def yun_box(e=Q()):
    """Yun Table I, published errors followed by fractional allowance e."""
    if not 0 <= e < 1:
        raise ValueError("invalid relative error")
    return tuple((yun(x).lo*(1-e),yun(x).hi*(1+e)) for x in Y_X)


def ordered(box):
    return box[0][1] < box[1][0] and box[1][1] < box[2][0]


def share(box):
    """Range of (G25-G20)/(G30-G20). Requires strict ordering throughout."""
    if not ordered(box):
        raise ValueError("cannot guarantee ordered inputs")
    (l0,h0),(l1,h1),(l2,h2) = box
    return (l1-h0)/(h2-h0), (h1-l0)/(l2-l0)


def common_share(e=Q(), extra=Q()):
    """Lower > upper excludes a common profile up to scale and shift."""
    intervals = {t:share(thermal_box(row,e,extra))
                 for t,row in matched_temperature_rows().items()}
    return (max((a,t) for t,(a,b) in intervals.items()),
            min((b,t) for t,(a,b) in intervals.items()))


def additive_breakpoint():
    """Smallest extra GPa per entry permitting a common profile."""
    pairs = {}
    for t, row in matched_temperature_rows().items():
        a,b,c = map(Q,row)
        pairs[t] = b-a,c-a
    # With independent half-width h, endpoints of share are
    # (b-a +- 2h)/(c-a). Eliminate share by all directed row pairs.
    h = max((x*v-y*u)/(2*(u+v)) for x,u in pairs.values()
            for y,v in pairs.values())
    return max(Q(),h-Q("0.005"))


def relative_bracket(n=35):
    lo,hi = Q(),Q("0.02")
    for _ in range(n):
        m = (lo+hi)/2
        if common_share(m)[0][0] > common_share(m)[1][0]:
            lo = m
        else:
            hi = m
    return lo,hi


def signs(e=Q(), qrow=ROOM):
    """Lower endpoints of Yun's excess and resonance second difference."""
    y0,y1,y2 = yun_box(e)
    g0,g1,g2 = thermal_box(qrow,e)
    return y1[0]-(3*y0[1]+y2[1])/4, g0[0]+g2[0]-2*g1[1]


def powers(d=Q(), e=Q()):
    """Necessary exponent interval for a common positive power onset.

    d is independent uncertainty in EACH printed composition, in at.%.
    e is fractional response uncertainty after printed bounds/rounding.
    An empty interval is a certificate. Nonempty does not imply feasible.
    """
    if not 0 <= d < 1:
        raise ValueError("composition intervals too wide")
    y0,y1,y2 = yun_box(e)
    g0,g1,g2 = gbox = thermal_box(ROOM,e)
    # y2 might overlap y1. For the upper ratio bound use the maximum
    # when y2 >= y1. A nonnegative baseline and power guarantee ordering.
    if not (y0[1] < y1[0] < y2[1] and ordered(gbox)):
        raise ValueError("ordered inputs not guaranteed")
    ry = (y2[1]-y0[1])/(y1[0]-y0[1])
    rg = (g2[0]-g0[0])/(g1[1]-g0[0])
    if ry >= 8/(2+2*d) or rg <= 10/(5-2*d):
        raise ValueError("insufficient opposite curvature margins")
    # Tau < 22+d by the Yun ratio. The other triple forces Tau above
    # its first point. The pure power must provide at least rg.
    tmin = 25-d-(5+2*d)/(rg-1)
    if not 20+d < tmin < 22+d:
        raise ValueError("bound assumes a threshold inside both intervals")
    g_upper = 8/(3-2*d)
    y_lower = (28-d-tmin)/(22+d-tmin)
    return ry,rg,tmin,g_upper,y_lower


def witnesses():
    """Two constructions with exact rational values. None are measurements."""
    t = (15,18,20,22,25,26,28,30)
    f = dict(zip(t,map(Q,("4.65","5.10","5.40","5.71","6.00","6.10","6.37","6.9625"))))
    y = (15,18,20,22,26,28)
    assert all(yun(x).allows(f[x]) for x in y)
    assert tuple(Q("1.41")+Q(".01")*(x-20)+Q(".8")*f[x] for x in G_X) == tuple(map(Q,ROOM))
    yquad = lambda u: Q("5.39")+Q(".17")*u+Q(".001")*max(0,u)**2
    gquad = lambda u: Q("5.73")+Q(".077")*u+Q(".0058")*max(0,u)**2
    assert all(yun(x).allows(yquad(x-20)) for x in y[:-1])
    assert not yun(28).allows(yquad(8))
    assert tuple(gquad(x-20) for x in G_X) == tuple(map(Q,ROOM))
    return f


def contrast(x):
    return x*(x-1)/(1+x*x)


def span(c):
    """Sharp bound for two zeros separated by c > 1. c=1 is just the limit."""
    if not isfinite(c) or c < 1:
        raise ValueError("need 1 <= c < infinity")
    r = sqrt(c)
    d = r+1/r
    return ((2+d+sqrt(d*(d+4)))/2)**2


def report():
    for e in (Q(),Q(".005"),Q(".01")):
        (a,t),(b,u) = common_share(e)
        y,g = signs(e)
        worst,v = min((signs(e,row)[1],key)
                      for key,row in matched_temperature_rows().items())
        print(f"e={float(e):.3%}: opposite margins {float(y):.8f}, {float(g):.8f} GPa")
        print(f"  share >= {float(a):.7f} at {t}, <= {float(b):.7f} at {u}. "
              f"Smallest thermal second diff {float(worst):.7f} at {v}")
    a,b = relative_bracket()
    print("Common thermal shape threshold:",
          f"[{float(a):.10%}, {float(b):.10%}] or {float(additive_breakpoint()):.8f} GPa")
    for d,e in ((Q(".2"),Q()),(Q(".1"),Q(".0025")),(Q(".025"),Q(".005"))):
        ry,rg,tmin,gup,ylo = powers(d,e)
        assert gup**4 < rg**5 and ylo**4 > ry**5
        print(f"d={float(d):.3f} e={float(e):.4f} RY <= {float(ry):.6f} "
              f"RG >= {float(rg):.6f} tau >= {float(tmin):.6f} "
              f"p >= {log(rg)/log(gup):.6f} p <= {log(ry)/log(ylo):.6f}")
    witnesses()
    print("at.% Ge / nominal coordination / reference C / resolved scales")
    for t,temp,n in RHEO:
        print(t, float(2+Q(t)/50), temp, n)
    print("c / minimum spectral span (limit for c=1)")
    for c in (1,2,10,100,600):
        print(c,f"{span(c):.8f}")


if __name__ == "__main__":
    if len(sys.argv)>1:
        if len(sys.argv) != 3 or sys.argv[1] != "--verify":
            raise SystemExit("usage: gese_spectra.py [--verify DIR]")
        verify(sys.argv[2])
    report()
