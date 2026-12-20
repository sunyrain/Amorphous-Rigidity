"""Exact finite audit for ENTROPY_REVIEW, both four-clock priors.

The partition includes every observation time, both sides of all test
intervals, and the threshold used to close boundary edges. The ordering
test below checks continuous clock values via labelled within-bin ranks.
"""
import unittest
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import prod

D = 32
E, LATE = 8, 28
TIMES = (4, 8, 16)
EXTRA = 24
EVENTS = (*TIMES, EXTRA)
GRID = sorted({0, D, LATE, *(x+j for x in EVENTS for j in (-1, 0, 1))})
LENS = dict(zip(GRID[:-1], (b-a for a, b in zip(GRID, GRID[1:]))))
# Each bin is [a/32,(a+width)/32), with endpoints of measure zero.
ORDERS = tuple(permutations(range(4)))


def cells(single):
    for t in product(LENS, repeat=4):
        if single and sum(x < E for x in t) != 1:
            continue
        # Under the single-early prior the density is 64/27.
        yield t, prod(LENS[x] for x in t)


def read(t, q):
    return tuple(int(x < q) for x in t)


def opening(t):
    return min(t[0], t[1], max(t[2], t[3]))


def signed(t, q, kind, single):
    """Implement the four elementary paired boxes of section 5.2."""
    a, b, c, d = t
    if not single or q < E:
        x, y = (a, c) if kind == 1 else (c, a)
        if min(y, b, d) < LATE:
            return 0
    elif q > E:
        x, y = (a, c) if kind == 1 else (c, a)
        if y >= E or min(b, d) < LATE:
            return 0
    else:
        y, other = (c, b) if kind == 1 else (b, c)
        if min(other, d) < LATE:
            return 0
        return int((a, y) == (q-1, q)) - int((a, y) == (q, q-1))
    return int(x == q-1) - int(x == q)


def target_slot(q, kind, single):
    return 0 if kind == 1 or (single and q == E) else 2


def paired(clock, q, kind, single):
    """Map a positive event to its negative twin, preserving coordinates
    not used in the event and not changing the within-bin coordinates."""
    t = list(clock)
    if single and q == E:
        i = 2 if kind == 1 else 1
        t[0], t[i] = t[i], t[0]
    else:
        i = target_slot(q, kind, single)
        a, r = t[i]
        t[i] = (2*q-1-a, r)
    return tuple(t)


def law(q, single):
    x = F(q, D)
    if not single:
        return 1-(1-x)**2*(1-x*x)
    return 2*x if q <= E else 1-F(1, 2)*(4*(1-x)/3)**3


def responses(single):
    """On which observations can each one-edge local factor be seen?"""
    all_cells = list(cells(single))
    out = {}
    for q, kind in product(EVENTS, (1, 2)):
        out[q, kind] = [(t, s*w) for t, w in all_cells
                        if (s := signed(t, q, kind, single))]
    return out


def masks():
    all_masks = product(range(3), repeat=len(TIMES))
    for word in sorted(all_masks, key=sum):
        if any(word):
            yield (*word, 0)
    for word in sorted(product((0, 2), repeat=len(TIMES)), key=sum):
        yield (*word, 1)
    yield (*(2 for _ in TIMES), 2)


def projected(t, mask):
    if mask[-1] == 2:
        return t
    values = [opening(t)] if mask[-1] else []
    for q, status in zip(TIMES, mask):
        if status == 2:
            values.extend(read(t, q))
        elif status == 1:
            values.append(int(opening(t) < q))
    return tuple(values)


def visible(slices, mask):
    signed_mass = defaultdict(int)
    for t, w in slices:
        signed_mass[projected(t, mask)] += w
    return any(signed_mass.values())


class EntropyReview(unittest.TestCase):
    def test_probabilities(self):
        for single in (False, True):
            total = 0
            marginals = defaultdict(int)
            direct = defaultdict(int)
            isolated = defaultdict(int)
            for t, w in cells(single):
                total += w
                for q in (*EVENTS, LATE):
                    for i, x in enumerate(t):
                        marginals[q, i] += (x < q)*w
                    direct[q] += (opening(t) < q)*w
                    isolated[q] += (min(t[2:]) >= q)*w
            self.assertEqual(F(total, D**4), F(27, 64) if single else 1)
            for q in (*EVENTS, LATE):
                x = F(q, D)
                for i in range(4):
                    self.assertEqual(F(marginals[q, i], total), x)
                self.assertEqual(F(direct[q], total), law(q, single))
                hidden = ((1-x)**2 if not single else
                          1-2*x if q <= E else F(1, 2)*(4*(1-x)/3)**2)
                self.assertEqual(F(isolated[q], total), hidden)

    def test_paired_cells(self):
        for single in (False, True):
            for (q, kind), tiles in responses(single).items():
                self.assertTrue(tiles)
                self.assertEqual(sum(w for _, w in tiles), 0)
                pos = sum(w for _, w in tiles if w > 0)
                slot = target_slot(q, kind, single)
                self.assertEqual(sum(w for t, w in tiles if t[slot] < q), pos)
                for t, w in tiles:
                    if w < 0:
                        continue
                    for ranks in ORDERS:
                        x = tuple(zip(t, ranks))
                        y = paired(x, q, kind, single)
                        s = tuple(a for a, _ in y)
                        self.assertEqual(paired(y, q, kind, single), x)
                        self.assertEqual(signed(s, q, kind, single), -1)
                        self.assertEqual(prod(LENS[a] for a in s), w)
                        for other in EVENTS:
                            if other != q:
                                self.assertEqual(read(t, other), read(s, other))
                        if kind == 1:
                            self.assertLess(opening(t), q)
                            self.assertGreaterEqual(opening(s), q)
                            self.assertLess(opening(s), LATE)
                        else:
                            # Equality of the value, not just a bin, for all
                            # possible orderings of within-bin coordinates.
                            self.assertEqual(opening(x), opening(y))

    def test_mixed_record_order(self):
        rows = list(masks())
        self.assertEqual(len(rows), 3**len(TIMES)+2**len(TIMES))
        for single in (False, True):
            box = responses(single)
            for i, word in enumerate(rows):
                controls = [key for key in zip(EVENTS, word) if key[1]]
                for earlier in rows[:i]:
                    self.assertFalse(all(visible(box[key], earlier)
                                         for key in controls))
                self.assertTrue(all(visible(box[key], word) for key in controls))

    def test_primary_composition_bounds(self):
        def u(x):
            return law((395*x-76)*D/12, False)
        self.assertEqual(u(F('0.195')), F(9005205601, 53084160000))
        self.assertEqual(u(F('0.2')), F(121, 256))
        self.assertEqual(u(F('0.22')), F(207055201, 207360000))
        self.assertLess(u(F('0.19572')), F('0.216'))
        self.assertGreater(u(F('0.19784')), F('0.3473'))


if __name__ == '__main__':
    unittest.main()
