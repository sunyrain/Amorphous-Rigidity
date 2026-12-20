"""Exact arithmetic for CHEMICAL_STRIP.md.

The universal dual uses row counts on the single active congruence class.
All bounds below are integers or Fractions.  No optimization library or
numerical tolerance is involved.  Arrays use zero-based pure-column and
layer indices.  Direction +1 denotes free saturation, -1 pinned motion.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd

S0 = 89
UPPER = {1: 76905, -1: 54445}
SLOPE = {1: F(858), -1: F(11536, 19)}
DIST = (0, 107, 62, 112, 105, 98, 91, 84, 77, 127,
        101, 56, 49, 118, 111, 123, 78, 71, 45)
MASKS = 128
POP = tuple(bin(i).count("1") for i in range(2*MASKS))


def minus(s):
    """First strict pinned-defect count at spacing P=s+1, s>=89."""
    r = (128*s+169) % 19
    z = 11536*s+7624+DIST[r]
    assert s >= S0 and z % 19 == 0
    return z//19


def plus(s):
    assert s >= S0
    return 858*s+543


def redundant(s):
    """First strict free redundancy (saturation alone is insufficient)."""
    return plus(s)+3+2*(s % 5 in (2, 4))


def width(n, sign):
    # Sum of the gap constants per inactive row.  For a negative
    # segment with n effective columns the terminal interval is extra.
    q = n//3
    base = F(7*(n-1), 2)-2*q+F(3*q*(q+1), n)
    return base+(3 if sign == -1 else 0)


def order_cost(seq, sign):
    """Minimum site penalty over all orders of this multiset of widths."""
    t = len(seq)
    L = 1
    for n in seq:
        L = n*L//gcd(n, L)
    den = (t-sign)*L
    p = 3*L+sum(3*L//n for n in seq)
    if p >= den or p <= 3*den//min(seq):
        return None

    @lru_cache(None)
    def least(left):
        if not left:
            return 0, ()
        delta = len(left)*p-sum(3*den//n for n in left)
        best = None
        for i, n in enumerate(left):
            if i and n == left[i-1]:
                continue
            old, order = least(left[:i]+left[i+1:])
            x = delta-(p if sign == 1 else 0)
            local = sum(3*den-abs(x-j*(3*den//n)) for j in range(n))
            val = old+local, order+(n,)
            if best is None or val < best:
                best = val
        return best

    value, order = least(seq)
    return F(p, den), F(value, den), order


def dual_table(sign, strict=False):
    """Exhaust the widths that can attain the proposed optimum for s=89.

    The leading-coefficient check is independent of the width pruning.
    All discarded larger widths or heights exceed the bounds by W>=6
    and W>=2(n-1), respectively.
    """
    assert not strict or sign == 1
    U = 76909 if strict else UPPER[sign]
    d = 5 if strict else (6 if sign == 1 else -1)
    target = SLOPE[sign]
    B = max((U+d)//S0, int(target)+1)
    c = {n: width(n, sign) for n in range(4, 2+B//2)}
    rows = []
    retained = {}
    lead = []
    for t in range(4+sign, 1+B//6):
        terms = {}
        for n, cost in c.items():
            # D/n is the denominator of the uniform-width bound.
            D = t*(n-3)-(3+sign)*n
            x = n*cost
            assert x.denominator == 1
            x = x.numerator
            compare = (t-sign)*t*x*target.denominator - D*target.numerator
            assert compare >= 0
            if compare == 0:
                lead.append((n, t))
            # A_n / t is the width's contribution after multiplying
            # the cutoff inequality by (t-sign).
            terms[n] = F((t-sign)*(t*S0*x-d*n)-U*D, n)

        low = min(terms.values())
        if low > 0:
            continue
        allowed = tuple(n for n, val in terms.items() if val+(t-1)*low <= 0)

        def multisets(left, acc=0, seq=()):
            if acc+left*low > 0:
                return
            if not left:
                yield seq
                return
            for n in allowed:
                if not seq or n >= seq[-1]:
                    yield from multisets(left-1, acc+terms[n], seq+(n,))

        count = 0
        for seq in multisets(t):
            data = order_cost(seq, sign)
            if data is None:
                continue
            p, penalty, order = data
            val = (S0*sum(c[n] for n in seq)-d+penalty)/(1-p)
            rows.append((val, order, p, penalty))
            count += 1
        retained[t] = allowed, count
    return sorted(rows), retained, tuple(lead)


def site_column(i, a, b):
    """Scaled dual excess and number of affected vertical edges.

    Seven-bit a and b select one increment of each height in column i.
    """
    cost = 0
    for h in range(7):
        d = 1 if i > h else -1
        q = 21*(h+1)-24*i
        k = ((a >> h) & 1)-((b >> h) & 1)
        cost += 192*(max(abs(d+k), 1)-1)+q*k
    for h in range(6):
        k = ((a >> h) & 1)-((b >> (h+1)) & 1)
        if k > 0:
            cost += 21*(6-h)
        if k < 0:
            cost += 21*(h+1)
    return cost, POP[b | (a << 1)]


def horizontal(i, previous_b, a):
    """Dual excess on the gap before column i, 1<=i<=7."""
    x = 128-24*i
    up = POP[a & ~previous_b]
    down = POP[previous_b & ~a]
    return ((128-x)*up+x*down if x > 0 else
            -x*up+(64+x)*down)


@lru_cache(None)
def level_sets():
    """Minimize over all binary supports on the 8 x 7 array of pairs.

    Keep only b in the rightmost column, and the total number of
    vertical edges touched.  Backtrack *all* ties with cost <=127.
    """
    T = MASKS
    inf = 10**8
    costs = [[0] for _ in range(T)]
    saved = [costs]
    for i in range(8):
        L = 8*i+1
        mid = [[inf]*L for _ in range(T)]
        for a in range(T):
            row = mid[a]
            for b in (range(T) if i else (0,)):
                c = horizontal(i, b, a) if i else 0
                for j, v in enumerate(costs[b]):
                    if v+c < row[j]:
                        row[j] = v+c
        costs = [[inf]*(L+8) for _ in range(T)]
        for b in range(T):
            row = costs[b]
            for a in range(T):
                c, u = site_column(i, a, b)
                for j, v in enumerate(mid[a]):
                    if v+c < row[j+u]:
                        row[j+u] = v+c
        saved.append(costs)

    def paths(i, b, k):
        if i < 0:
            yield ()
            return
        target = saved[i+1][b][k]
        for a in range(T):
            c, u = site_column(i, a, b)
            j = k-u
            if j < 0 or j > 8*i or c > target:
                continue
            for bp in (range(T) if i else (0,)):
                h = horizontal(i, bp, a) if i else 0
                if c+saved[i][bp][j]+h == target:
                    for left in paths(i-1, bp, j):
                        yield left+((a, b),)

    minima = tuple(min(row[k] for row in costs) for k in range(65))
    assert minima[0] == minima[64] == 0 and min(minima[1:64]) > 0
    gain = tuple((19*k-v)//64 for k, v in enumerate(minima))
    for k, v in enumerate(minima):
        assert 19*k-v == 64*gain[k]
        for r in range(19):
            assert DIST[(r+gain[k]) % 19] <= DIST[r]+v
    assert all(DIST[(r+1) % 19]+45 >= DIST[r] for r in range(19))
    choices = {}
    for k in range(1, 64):
        if minima[k] <= max(DIST):
            choices[k] = tuple(path for b in range(T) if costs[b][k] == minima[k]
                               for path in paths(7, b, k))
    return minima, gain, choices


def optimal_levels(r):
    """All nested optimal walks with zero contact slack."""
    minima, gain, choices = level_sets()

    def sequences(goal, start=1):
        if goal == 0:
            yield ()
            return
        for k in choices:
            if k < start:
                continue
            previous = (goal-gain[k]) % 19
            if minima[k]+DIST[previous] == DIST[goal]:
                for tail in sequences(previous, k):
                    yield (k,)+tail

    for ks in sequences(r):
        for levels in product(*(choices[k] for k in ks)):
            if all(all((x | y) == y for left, right in zip(u, v)
                       for x, y in zip(left, right))
                   for u, v in zip(levels, levels[1:])):
                yield sum(gain[k] for k in ks), levels


def negative_heights(s, g=0, levels=()):
    """Exact baseline with the selected nested integer increments."""
    a = {}
    b = {}
    z = 128*s+169-g
    assert z % 19 == 0
    for h in range(7):
        for i in range(8):
            d = 1 if i > h else -1
            if i:
                b[i, h] = b[i-1, h]+s*(1 if i <= 5 else -1)-d
            elif h:
                b[i, h] = a[i, h-1]
            else:
                b[i, h] = z//19
            a[i, h] = b[i, h]+d
    for level in levels:
        for i, (x, y) in enumerate(level):
            for h in range(7):
                a[i, h] += (x >> h) & 1
                b[i, h] += (y >> h) & 1
    return a, b


def positive_heights(s, strict=False):
    """9 columns, 11 layers. The middle zero-slope gap absorbs rounding."""
    slack = int(strict and s % 5 in (2, 4))
    edges = redundant(s)+slack if strict else plus(s)
    target = edges+120*s+15
    u, v = next((i, j) for i, j in product(range(3), repeat=2)
                if (target-24*i-21*j) % 30 == 0)
    z = (target-24*u-21*v)//30
    C = (z+2*s+1)//3
    B = z-2*C
    a = {}
    b = {}
    for h in range(11):
        for i in range(9):
            d = (1 if i >= h else -1 if i+1 < h
                 else (u-1 if i < 3 else v-1))
            if h:
                b[i, h] = a[i, h-1]
            elif i in (0, 3):
                b[i, h] = B if i == 0 else C
            else:
                b[i, h] = b[i-1, h]+(s if i < 3 else -s)-d
            a[i, h] = b[i, h]+d
            if i == 3:
                assert abs(a[i, h]-b[i-1, h]) <= s
    return a, b


def gap(u, v, sign, s):
    up, down = (1, 2) if sign == 1 else (2, 1)
    return min(2*u+up*v, 4*s+max(0, up*(v-u-s), down*(u-v-s)))


def score(a, b, sign, s):
    """Evaluate compressed budget H and available marker count."""
    pairs = set(a) | set(b)
    assert all(a.get(z, 0) >= 0 and b.get(z, 0) >= 0 for z in pairs)
    cost = slots = 0
    for z in pairs:
        u, v = a.get(z, 0), b.get(z, 0)
        if u+v:
            cost += 6*max(1, abs(u-v))+sign*(u-v)
    for i, h in pairs | {(i-1, h) for i, h in pairs}:
        cost += 2*gap(b.get((i, h), 0), a.get((i+1, h), 0), sign, s)
    for i, h in pairs | {(i, h-1) for i, h in pairs}:
        u, v = a.get((i, h), 0), b.get((i, h+1), 0)
        cost += 3*abs(u-v)
        slots += min(u, v) if sign == 1 else max(u, v)
    assert cost % 2 == 0
    return cost//2, slots


def tight_negative(s):
    """All height arrays giving a zero-slack optimal nested cover."""
    residue = (128*s+169) % 19
    target = minus(s)
    unique = set()
    for g, levels in optimal_levels(residue):
        a, b = negative_heights(s, g, levels)
        if score(a, b, -1, s) != (target-1, target):
            continue
        pair = tuple((a[z], b[z]) for z in sorted(a))
        if pair in unique:
            continue
        unique.add(pair)
        yield a, b


def centres(a, b, s=89):
    """Doubled centres of pure-row intervals, normalized by min B[0,0]=0.

    The equalities asserted here were found by the exhaustive height
    enumeration for P=90.  This function need not apply to other widths.
    """
    assert all(abs(a[z]-b[z]) <= 1 for z in a)
    assert all(a[0, h] != b[0, h] for h in range(7))
    ca, cb = {}, {}

    def visit(h, i):
        if i == 8:
            yield from visit(h+1, 0)
            return
        if h == 7:
            yield ca.copy(), cb.copy()
            return
        z = i, h
        if i:
            d = s-abs(a[z]-b[i-1, h])
            assert 0 <= d <= 2
            center = cb[i-1, h]-s
            possible = range(center-d, center+d+1, 2)
        elif h:
            assert a[i, h-1] == b[z]
            possible = [ca[i, h-1]+1]
        else:
            possible = [b[z]]
        for x in possible:
            for diff in ([1] if a[z] != b[z] else [0, 2]):
                y = x-diff
                if h and abs(y-ca[i, h-1]) > abs(a[i, h-1]-b[z]):
                    continue
                assert (x-a[z]+1) % 2 == (y-b[z]+1) % 2 == 0
                ca[z], cb[z] = x, y
                yield from visit(h, i+1)

    yield from visit(0, 0)


def marker_intervals(a, b, ca, cb):
    """Represent each of the 64 rows of active vertical edges by one interval."""
    out = []
    for i in range(8):
        for h in range(-1, 7):
            z, w = (i, h), (i, h+1)
            length, center = ((a[z], ca[z]) if a.get(z, 0) > b.get(w, 0)
                              else (b[w], cb[w]))
            out.append((length, (center-length+1)//2))
    return tuple(out)


def pattern_counts():
    keys, counts = set(), []
    for a, b in tight_negative(S0):
        new = {marker_intervals(a, b, ca, cb) for ca, cb in centres(a, b)}
        assert all(sum(n for n, x in k) == minus(S0) for k in new)
        counts.append((len(new), len(new-keys)))
        keys.update(new)
    return counts, len(keys)


def report():
    for sign in (1, -1):
        rows, retained, lead = dual_table(sign)
        print("sign", sign, "uniform slope minimizers", lead)
        print("multisets", retained)
        print("two best dual bounds", rows[:2])
        assert rows[0][0] == (F(76905) if sign == 1 else F(1034328, 19))
        assert rows[1][0] > UPPER[sign]
    strict_rows, _, _ = dual_table(1, strict=True)
    print("strict-free first three", strict_rows[:3])
    assert strict_rows[2][0] > 76909
    minima, gain, _ = level_sets()
    print("binary minimum S[k]", minima)
    print("binary gain g[k]", gain)
    for s in range(89, 108):
        a, b = positive_heights(s)
        assert score(a, b, 1, s) == (plus(s)+6, plus(s))
        a, b = next(tight_negative(s))
        assert score(a, b, -1, s) == (minus(s)-1, minus(s))
        a, b = positive_heights(s, strict=True)
        assert score(a, b, 1, s) == (redundant(s)+5,
                                     redundant(s)+(s % 5 in (2, 4)))
        print("period, negative, positive, strict free",
              s+1, minus(s), plus(s), redundant(s))
    print("numbers of interval patterns", pattern_counts())


if __name__ == "__main__":
    report()
