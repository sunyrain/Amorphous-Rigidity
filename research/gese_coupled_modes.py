"""Paired-temperature resonance test; no spectra or atom coordinates are fitted."""
from fractions import Fraction as F
from math import asinh, exp, log, pi, sqrt

# Selected facts from Gueguen et al., Tables I and II in the HAL manuscript.
# Temperature/Tg, Young and shear modulus (GPa), decimal log viscosity (Pa s).
# The two resonances use different types of specimens.
TG = {20: 416, 25: 498, 30: 579}
ROWS = {
    20: {"RT": ("14.73", "5.73", "x"),
         "0.955": ("12.26", "4.98", "14.04"),
         "0.960": ("12.23", "4.97", "13.91"),
         "1.000": ("11.88", "4.81", "12.87"),
         "1.080": ("10.76", "4.38", "10.81")},
    25: {"RT": ("16.1", "6.26", "x"),
         "1.000": ("13.00", "5.30", "12.29"),
         "1.003": ("12.94", "5.27", "12.21"),
         "1.080": ("11.50", "4.65", "10.30")},
    30: {"RT": ("17.9", "7.08", "x"),
         "0.965": ("16.19", "6.41", "13.40"),
         "1.080": ("14.38", "5.81", "10.30")},
}
R0 = F(5, 2)
HALF_PERCENT = F(1, 200)


def widen(number, e=HALF_PERCENT):
    """Round first, then allow independent multiplicative perturbations."""
    if not 0 <= e < 1:
        raise ValueError("relative error outside [0,1)")
    dx = F(1, 2 * 10**len(number.split(".")[1]))
    return (F(number)-dx)*(1-e), (F(number)+dx)*(1+e)


def interval(y, g, e=HALF_PERCENT):
    ymin, ymax = widen(y, e)
    gmin, gmax = widen(g, e)
    return ymin / (R0*gmax), ymax / (R0*gmin)


def extremes(rows, e=HALF_PERCENT):
    pairs = {t: interval(y, g, e) for t, (y, g, _) in rows.items()}
    return (max((a, t) for t, (a, b) in pairs.items()),
            min((b, t) for t, (a, b) in pairs.items()),
            sum(a > 1 for a, _ in pairs.values()),
            sum(b < 1 for _, b in pairs.values()))


def drift(above, below, loss):
    """Lower bound on h_cold/h_hot, assuming both endpoint loss tangents <= loss."""
    if not (0 < below < 1 < above and 0 < loss <= 1):
        raise ValueError("need a sign reversal and a positive loss budget <= 1")

    def f(a):
        return 2*asinh((a-1)/(2*loss*sqrt(a))) - .5*log(a)
    return exp(f(float(above)) - f(float(below)))


def thermal_order(ge, rows, e=HALF_PERCENT):
    """Largest possible temperature buffer for Y(lower T)<2.5 G(higher T)."""
    pairs = [(F(u)-F(t), -interval(y, g, e)[1], t, u)
             for t, (y, _, _) in rows.items() if t != "RT"
             for u, (_, g, _) in rows.items() if u != "RT" and F(u) > F(t)
             if interval(y, g, e)[1] < 1]
    if not pairs:
        return None
    span, neg_a, t, u = max(pairs)
    return span*TG[ge], -neg_a, t, u


def spectrum_bounds(ge, t, eta_floor, min_hz=1000, e=HALF_PERCENT):
    """Conditional liquid response. For A<1 the Y mode is the lower frequency."""
    y, g, _ = ROWS[ge][t]
    a_hi = interval(y, g, e)[1]
    if a_hi >= 1:
        raise ValueError("sign of dispersion not robust")
    d_lo = float(1/a_hi-1)
    omega = 2*pi*min_hz
    tau_scale = eta_floor / (1.e9*float(widen(y, e)[1]/R0))
    return (d_lo, 1/(omega*sqrt(d_lo)),
            tau_scale - 1/omega, (omega*tau_scale-1)*sqrt(d_lo))


def evaluate(branches, omega):
    """List of (spring stiffness, relaxation time) in Pa and seconds."""
    s = d = 0.
    for amp, tau in branches:
        u = omega*tau
        s += amp*u*u/(1+u*u)
        d += amp*u/(1+u*u)
    return s, d


def two_times(a, b, eta, f_lo, f_hi):
    """Example with no equilibrium spring, specified S_lo=a, S_hi=b and eta.

    The frequencies are illustrative. This is a moment witness, not an
    estimate of a relaxation spectrum.
    """
    omega = 2*pi*f_lo
    r = f_hi / f_lo
    d = b/a - 1
    if not 0 < d < r-1:
        raise ValueError("need 1 < b/a < f_hi/f_lo")
    M = omega*eta/a
    u = 1/sqrt(r)
    low = sqrt(((r*r-1)/d-1)/(r*r))
    if M <= low + 1/low:
        raise ValueError("eta too low for this construction")

    def pair(v):
        dv = (r*r - 1)/(1 + r*r*v*v)
        w = (d-dv)/(r-1-dv)
        return w*(u + 1/u)+(1-w)*(v+1/v), w

    high = max(M, 2*low)
    while pair(high)[0] < M:
        high *= 2
    for _ in range(96):
        mid = (low + high) / 2
        if pair(mid)[0] < M:
            low = mid
        else:
            high = mid
    v = (low + high)/2
    _, w = pair(v)
    return [(a*w*(1+1/u**2), u/omega), (a*(1-w)*(1+1/v**2), v/omega)]


def report(data):
    for ge, rows in data.items():
        for e in (F(0), HALF_PERCENT, F(1, 100)):
            (hi, t), (lo, u), pos, neg = extremes(rows, e)
            m = drift(hi, lo, .1) if hi > 1 > lo else None
            buf = thermal_order(ge, rows, e)
            print(f"Ge {ge}%, e={float(e):.3f}: "
                  f"positive {pos}, negative {neg}, "
                  f"above {float(hi):.7f} at {t}, below {float(lo):.7f} at {u}, "
                  f"h ratio >= {m}, buffer {buf}")
        (hi, _), (lo, _), *_ = extremes(rows, F(0))
        print("error ceiling for sign reversal (%)",
              100*float(min((hi-1)/(hi+1), (1-lo)/(1+lo))))


def main():
    report(ROWS)
    for ge, t, power in ((20, "1.080", 10.80), (25, "1.000", 12.28)):
        print("conditional d, fastest-upper(s), slowest-lower(s), ratio",
              ge, spectrum_bounds(ge, t, 10**power))
    y, g, eta = map(float, ROWS[20]["1.080"])
    w = two_times(1e9*y/2.5, 1e9*g, 10**eta, 5000, 8000)
    print("witness", w, "Pa s", sum(m*tau for m, tau in w))
    for hz in (5000, 8000):
        s, d = evaluate(w, 2*pi*hz)
        print("Hz, storage and loss (GPa), tan(delta)", hz, 1e-9*s, 1e-9*d, d/s)


if __name__ == "__main__":
    main()
