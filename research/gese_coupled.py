"""Audit valence repair in published Ge-Se first-neighbour tables.

Fractions concern Se centres.  The unknown balance of each table can be
assigned to any target class for free.  No model coordinates are generated.
Run from the project root with python3 -B research/gese_coupled.py.
"""
from fractions import Fraction as F
from itertools import product

# Lower shares only; each row lists increasing numbers of Se neighbours.
# Values are in percent.  Use reported errors (M09), last-place rounding
# (M13), or an explicitly assumed reading margin (B16).
SOURCE = {
    "M09-20": (20, "1", {2: [23, 47, 26]}),
    "M13-10": (10, ".05", {1: [".2"], 2: ["7.3", "28.4", "61.6"],
                            3: [0, 0, ".8", ".7"]}),
    "M13-20": (20, ".05", {1: [".4", ".1"], 2: ["27.9", "41.9", "28.4"],
                            3: [".1", ".2", ".4", ".5"]}),
    "M13-25": (25, ".05", {1: [".4"], 2: ["42.3", "41.6", "13.7"],
                            3: [".6", ".6", ".8"]}),
    "B16-20": (20, "1", {2: [27, 44, 28]}),
}
NMR = {10: (F(".660"), F(".605")), 20: (F(".347"), F(".292")),
       25: (F(".209"), F(".154"))}
# COMPOSITION_PATH (C4),(C5): at 20% D=15u=34-48u.
BROAD = F(1, 2) - 47 / (4 * (76 + 3 * F(34, 63)))
MODELS = {"380": F(105, 304), "nmr": NMR[20][0],
          "broad": BROAD, "exchange": F(747, 2400)}
REGIMES = ("==", "--", "++", "-+", "+-")


def shares(name, error_pp=None):
    _, err, data = SOURCE[name]
    margin = F(err if error_pp is None else error_pp)
    if margin < 0:
        raise ValueError("nonnegative percentage-point error needed")
    p = {(n - i, i): max(F(0), F(v) - margin) / 100
         for n, row in data.items() for i, v in enumerate(row) if v}
    if sum(p.values()) > 1:
        raise ValueError("incompatible lower shares")
    return p


def target(x, q):
    """Ideal number fractions ordered by j=0,1,2 Ge neighbours."""
    d = 4 * x / (1 - x) - 1
    t = (q, 1 - 2*q - d, q + d)
    if min(t) < 0:
        raise ValueError("marginals do not fit the ideal valence rule")
    return t


def mismatch(p, t):
    """Se centres whose post-cutoff label must differ at a common cutoff."""
    return sum(max(F(0), p.get((j, 2-j), 0) - t[j]) for j in range(3))


def need(old, new, sign):
    if sign == "=":
        return abs(new - old)
    if sign == "-":
        return max(new - old, 0)
    if sign == "+":
        return max(old - new, 0)
    raise ValueError("cutoff sign must be =, + or -")


def costs(g, s, regime):
    """Twice the forced edit cost per old Se atom and target class."""
    return tuple(2 * need(g, j, regime[0]) + need(s, 2-j, regime[1])
                 for j in range(3))


def dual(p, t, regime, v):
    # Omitted mass is a row of three zeros. Eliminate its row potential,
    # as well as those for the observed classes.
    answer = sum(tj*vj for tj, vj in zip(t, v))
    for (g, s), mass in p.items():
        row = costs(g, s, regime)
        answer += mass * min(w-z for w, z in zip(row, v))
    return answer - (1 - sum(p.values())) * max(v)


def edit_bound(p, x, q, regime):
    """Fraction of the ideal #edges, plus the maximizing certificate."""
    t = target(x, q)
    vals = ((0, a, a+b) for a, b in product(range(-3, 4), repeat=2))
    best, v = max((dual(p, t, regime, v), v) for v in vals)
    return best * (1 - x) / (2 * (1 + x)), v


def bounds(name, q, error_pp=None):
    x = F(SOURCE[name][0], 100)
    p = shares(name, error_pp)
    t = target(x, q)
    out = {regime: edit_bound(p, x, q, regime) for regime in REGIMES}
    return mismatch(p, t), out


def pure_se_cap(p):
    """Bound the raw (0 Ge, 2 Se) abundance, even with arbitrary other valences."""
    return (1 - sum(w for (g, s), w in p.items() if s < 2),
            1 - sum(w for (g, s), w in p.items() if g > 0))


def permitted(name, budget, regime, error_pp=None):
    """All q not ruled out by the site transport bounds at a fixed edit budget."""
    x = F(SOURCE[name][0], 100)
    d = 4*x/(1-x)-1
    lo, hi = max(F(0), -d), (1-d)/2
    t0 = (0, 1-d, d)
    p = shares(name, error_pp)
    for a, b in product(range(-3, 4), repeat=2):
        v = (0, a, a+b)
        c = F(budget)*2*(1+x)/(1-x)-dual(p, t0, regime, v)
        slope = b-a
        if slope > 0:
            hi = min(hi, c / slope)
        elif slope < 0:
            lo = max(lo, c / slope)
        elif c < 0:
            return None
    return (lo, hi) if lo <= hi else None


def report(name, label, q, error_pp=None):
    miss, out = bounds(name, q, error_pp)
    a, b, c, d, e = [out[k][0] for k in REGIMES]
    marks = [v for _, v in out.values()]
    vals = [miss, a, b, c, min(b, c), min(b, c, d, e)]
    print(f"{name:7s} {label:10s} {100*float(q):9.5f}",
          *(f"{100*float(x):9.5f}" for x in vals), marks)


def main():
    print("All entries in %.   q     Se-label      fixed      lower     higher"
          "     common    separate    dual certificates (fixed, --, ++, -+, +-)")
    for name, (t, _, _) in SOURCE.items():
        report(name, "NMR-centre", NMR[t][0])
        report(name, "NMR-low", NMR[t][1])
    for label in ("380", "broad", "exchange"):
        report("M13-20", label, MODELS[label])
    for name in ("M13-20", "M13-25"):
        report(name, "1pp-error", NMR[SOURCE[name][0]][0], "1")
    print("B16 threshold-change columns require a fixed cutoff per species pair.")
    for name in ("M13-20", "M13-25"):
        print(name, "pure-Se caps (down, up)", pure_se_cap(shares(name)))
        for budget in ("0", ".01", ".05"):
            print(name, "budget", budget, "intervals (--, ++, -+, +-):",
                  [permitted(name, budget, r) for r in REGIMES[1:]])


if __name__ == "__main__":
    main()
