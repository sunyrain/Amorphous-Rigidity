"""Independent interval edge counts for CHEMICAL_STRIP.md.

Each occupied triangle row is represented by an integer half-open
interval on y=z_2.  This checks the original undirected capacities,
not only the compressed two-dimensional objective.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_strip as cs


def interval(length, center):
    """Center is twice the midpoint of occupied integer labels."""
    assert (center-length+1) % 2 == 0
    start = (center-length+1)//2
    return start, start+length


def mid(x):
    return x[0]+x[1]-1


def length(x):
    return x[1]-x[0]


def overlap(x, y, shift=0):
    return max(0, min(x[1], y[1]+shift)-max(x[0], y[0]+shift))


def lifted(a, b, s, sign, positions=None):
    """Fill each nonpure row, keeping the full original strip spacing."""
    n = max(i for i, h in a)+1
    t = max(h for i, h in a)+1
    P = s+1
    A = {}
    B = {}

    def centered(q, z):
        return interval(q, z+(z-q+1) % 2)

    for (i, h), size in a.items():
        x = i*P
        if positions:
            ca, cb = positions
            A[x, h] = interval(size, ca[i, h])
            B[x, h] = interval(b[i, h], cb[i, h])
        else:
            A[x, h] = centered(size, h-x)
            B[x, h] = centered(b[i, h], h-x-1)
    for h in range(t):
        for i in range(n if sign < 0 else n-1):
            left, right = i*P, (i+1)*P
            q = length(B[left, h])
            goal = length(A.get((right, h), (0, 0)))
            direction = (goal > q)-(goal < q)
            idle = max(0, s-abs(goal-q))
            if positions and i < n-1:
                err = mid(A[right, h])-mid(B[left, h])+s
                assert abs(err) <= idle and (err+idle) % 2 == 0
                positive = (err+idle)//2
            else:
                positive = 0
            for r in range(s):
                x = left+1+r
                A[x, h] = B[x-1, h]
                d = 0 if r < idle else direction
                q += d
                assert q > 0
                if positions:
                    k = 1 if d else (0 if r < positive else 2)
                    B[x, h] = interval(q, mid(A[x, h])-k)
                else:
                    B[x, h] = centered(q, h-x-1)
            if positions and i < n-1:
                assert B[right-1, h] == A[right, h]
    return A, B


def original_counts(a, b, P):
    """Use only original edge definitions, never the dual formula."""
    N = sum(map(length, a.values()))+sum(map(length, b.values()))
    incident_twice = inside = internal = external = 0
    for (x, h), u in a.items():
        w = 3 if x % P == 0 else 4
        incident_twice += 12*length(u)
        v = b.get((x, h), (0, 0))
        inside += w*(overlap(u, v)+overlap(u, v, 1))
        inside += w*overlap(u, b.get((x-1, h), (0, 0)))
        if x % P == 0:
            k = overlap(u, b.get((x, h+1), (0, 0)))
            internal += k
            external += length(u)-k
            inside += 3*k
    for (x, h), v in b.items():
        pure = x % P == 0
        local = 9 if pure else 8
        third = 3 if (x+1) % P == 0 else 4
        incident_twice += (local+third)*length(v)
        if pure:
            external += length(v)
    return N, 6*N-inside, incident_twice-inside-6*N, internal, external


class Strip(unittest.TestCase):

    def test_both_sides_and_edge_counts(self):
        for s in range(89, 108):
            for sign in (-1, 1):
                for actual_s in (s, s+19, s+38):
                    pair = (cs.positive_heights(actual_s) if sign == 1
                            else next(cs.tight_negative(actual_s)))
                    A, B = lifted(*pair, actual_s, sign)
                    _, hp, hm, inter, touch = original_counts(A, B, actual_s+1)
                    if sign == 1:
                        self.assertEqual(hp-6, cs.plus(actual_s))
                        self.assertEqual(inter, hp-6)
                    else:
                        self.assertEqual(hm+1, cs.minus(actual_s))
                        self.assertEqual(touch, hm+1)

    def test_strict_free_threshold(self):
        rows, retained, lead = cs.dual_table(1, strict=True)
        self.assertEqual(len(rows), 182)
        self.assertEqual([z[0] for z in rows[:3]],
                         [76908, F(3614721, 47), F(2384182, 31)])
        self.assertEqual(rows[1][2], F(85, 132))
        self.assertEqual((76909-rows[1][0])*(1-rows[1][2]), F(1, 66))
        self.assertEqual(cs.redundant(89), 76910)
        for s in range(89, 109):
            attainable = {(24*u+21*v) % 30 for u in range(3) for v in range(3)}
            self.assertEqual((978*s+561) % 30 in attainable, s % 5 in (0, 1, 3))
            pair = cs.positive_heights(s, strict=True)
            A, B = lifted(*pair, s, 1)
            _, hp, hm, inter, touch = original_counts(A, B, s+1)
            self.assertEqual(hp-5, cs.redundant(s))
            self.assertEqual(inter-hp+5, int(s % 5 in (2, 4)))
        for i in range(1, 10):
            for h in range(1, 12):
                j = h-i-1
                for d in range(-6, 7):
                    score = 9*max(1, abs(d))+j*d-9+abs(j)
                    self.assertGreaterEqual(score, 0)
                    if score == 1:
                        self.assertIn((j, d), [(-1, 0), (1, 0), (-8, 2), (8, -2)])
                        neighbors = sum((r <= 3) == (i <= 3) and 1 <= r+j+1 <= 11
                                        for r in range(1, 10))
                        self.assertGreaterEqual(neighbors, 2)

    def test_width_duals(self):
        for sign in (-1, 1):
            for n in range(4, 450):
                c = sum(4-abs(F(3*i, n)-(1 if sign == 1 else 2))
                        for i in range(1, n))
                self.assertEqual(c+(3 if sign == -1 else 0), cs.width(n, sign))
            rows, retained, lead = cs.dual_table(sign)
            if sign == 1:
                self.assertEqual(lead, ((9, 11), (8, 12), (9, 12)))
                self.assertEqual(len(rows), 181)
                self.assertEqual(rows[0][:3], (76905, (9,)*11, F(2, 3)))
                self.assertEqual(rows[1][0], F(3614589, 47))
            else:
                self.assertEqual(lead, ((8, 7),))
                self.assertEqual(len(rows), 32)
                self.assertEqual(rows[0][:3], (F(1034328, 19), (8,)*7, F(45, 64)))
                self.assertEqual(rows[1][0], F(1579461, 29))

    def test_motif_translation_classes(self):
        count = []
        patterns = set()
        for a, b in cs.tight_negative(89):
            current = set()
            for pair in cs.centres(a, b):
                A, B = lifted(a, b, 89, -1, positions=pair)
                N, hp, hm, inter, touch = original_counts(A, B, 90)
                self.assertEqual((hm, touch), (54444, 54445))
                key = []
                for x in range(0, 8*90, 90):
                    for h in range(-1, 7):
                        u = A.get((x, h))
                        v = B.get((x, h+1))
                        if u and v:
                            self.assertEqual(overlap(u, v), min(length(u), length(v)))
                            z = u if length(u) > length(v) else v
                        else:
                            z = u or v
                        key.append(z)
                self.assertEqual(key[0][0], 0)
                current.add(tuple(key))
            count.append((len(current), len(current-patterns)))
            patterns |= current
        self.assertEqual(count, [(4, 4), (6, 6), (4, 4), (4, 0), (6, 0), (4, 4)])
        self.assertEqual(len(patterns), 18)

    def test_binary_costs_and_modular_certificate(self):
        minima, gain, states = cs.level_sets()
        self.assertEqual(len(minima), 65)
        # Independent shortest paths by at most 18 arcs of nonnegative cost.
        distance = [0]+[10**6]*18
        for _ in range(18):
            distance = [min(distance[(i-g) % 19]+cost
                            for g, cost in zip(gain, minima))
                        for i in range(19)]
        self.assertEqual(tuple(distance), cs.DIST)
        self.assertEqual([len(states[i]) for i in (40, 43, 58, 61)], [1, 1, 2, 6])
        self.assertEqual(sum(1 for _ in cs.optimal_levels(9)), 6)
        self.assertEqual([r for r in range(19)
                          if distance[(9+r) % 19]+45*r == 127], [0])

    def test_interface_and_nominal_chemistry(self):
        def caps(j, d):
            if j % 90 == 0:
                return 3, 3
            return ((0, 0), (4, 4), (3, 5), (5, 3))[d]
        b_deviation = []
        for x in range(90):
            from_a = [caps(x, i) for i in range(4)]
            from_b = [caps(x+(i == 3), i) for i in range(4)]
            self.assertEqual(sum(p[0] for p in from_a), 12)
            self.assertEqual(sum(p[1] for p in from_b), 12)
            b_deviation.append(sum(sum(p)//2 for p in from_b)-12)
        self.assertEqual(b_deviation, [1]+[0]*88+[-1])
        self.assertEqual(3*89+40*6+49*5+8+2*20, 800)
        self.assertEqual(F(2*20, 800), F(1, 20))
        self.assertEqual(F(18*200, 1000**2), F(9, 2500))
        self.assertEqual((cs.minus(89), cs.plus(89)), (54445, 76905))


if __name__ == "__main__":
    unittest.main()
