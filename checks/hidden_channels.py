"""Exact checks for the arbitrary-statistics transition at 20% Ge."""
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import hidden_channels as hc
from research import periodic_case as c


class HiddenChannelTests(unittest.TestCase):
    def test_switched_stars_and_shells(self):
        count, ge, cases, gg, ss, lo, hi, nb, cross, guard = hc.distances()
        self.assertEqual((count, ge), (17,[6,22,30,32,45,55,56]))
        self.assertEqual(cases, {0:68265, 1:7452, 2:100})
        self.assertEqual(gg, [73,73])
        self.assertEqual(ss, [{False:7,True:3}]*2)
        self.assertTrue(2.3177 < lo < hi < 2.4123 and nb > 2.9745)
        self.assertGreater(cross, 7.6617)
        self.assertGreater(guard, 3e-6)

    def test_cross_pairs_distinct_origins(self):
        L, unit, cells, moved = hc.states()
        # Direct image loop, also for equal slot numbers. All farther
        # images have at least one component > L/2 by the range assertion.
        for p in cells:
            for x in p:
                self.assertTrue(all(-L//4 < q < 5*L//4 for q in x))
        for i, j, a, b in product(moved, moved, range(2), range(2)):
            x = cells[a][i]
            y = cells[b][j]
            for vec in product((-1,0,1), repeat=3):
                if any(vec):
                    norm = sum((z-u+L*t)**2 for u,z,t in zip(x,y,vec))
                    self.assertGreater(10000**2 * norm, (76617*unit)**2)

    def test_graph_changes(self):
        v = hc.local_stars(hc.states()[-1])
        self.assertEqual(v[45], (0,0,-1))
        self.assertEqual(v[55], (-1,1,0))
        self.assertTrue(all(x==c.ZERO for i,x in v.items() if i not in (45,55)))
        self.assertTrue(all(i>=76 or j>=76 for s in (False, True)
                            for i,j,g in hc.bond_set(s)))

    def test_signed_interpolation(self):
        for d in (2,3,4,7,8,9,16,32):
            m, pi, prob = hc.check_law(d)
            self.assertGreater(pi, F(15,19))
            self.assertEqual(m, 16*d*d)
            self.assertGreater(prob, 0)
            for A in (64,68,211):
                m, pi, prob = hc.check_law(d, A, hc.sparse_law)
                self.assertGreater(pi, F(5,6))
                self.assertLess(m*prob, F(9,4))
                self.assertGreaterEqual(m*prob, 1)
        self.assertEqual(hc.check_law(2,64,hc.sparse_law), (64,F(55,63),F(1,56)))

    def test_direct_hypergeometric(self):
        for d in range(2,8):
            m, plus, minus = hc.sparse_law(d)
            for e in range(d+1):
                for t in range(d-e+1):
                    # Count the ways to complete fixed positions, with no
                    # use of the falling-factorial formula in the source.
                    def fixed(table):
                        return sum(p*F(comb(m-e-t,u-e),comb(m,u))
                                   for u,p in table.items() if e<=u<=m-t)
                    self.assertEqual(fixed(plus),fixed(minus))
                    self.assertEqual(fixed(plus),hc.pattern_prob(plus,m,e,t))

    def test_boxes_and_gaps(self):
        b = 17
        for m in (2,3,5,8,9):
            n, gap = hc.check_layout(m,b)
            self.assertGreater(n,0)
            self.assertGreaterEqual(gap[0], min(m*b,8*b)+1)
            self.assertGreaterEqual(gap[1], 2*m*b+1)
        self.assertEqual(hc.check_layout(),(20720,(161,201)))

    def test_rigid_subtraction_identity(self):
        # Formula used in CHANNEL_ENERGY section 3, for a discrete test
        # cloud with centred covariance sigma^2 I and a symmetric moment.
        points = list(product((-2,0,2),repeat=3))
        def w(x):
            a,b,d = x
            return (a+3*d+b*d, 2*b+a*d, 3*a+2*d+a*b)
        def dot(v,t):
            return sum(i*j for i,j in zip(v,t))
        def diff(x,y):
            return tuple(i-j for i,j in zip(x,y))
        def avg(values):
            return F(sum(values),len(points))
        M = [[avg(w(x)[i]*x[j] for x in points) for j in range(3)] for i in range(3)]
        self.assertEqual(M,list(map(list,zip(*M))))
        self.assertEqual(tuple(avg(w(x)[i] for x in points) for i in range(3)),(0,0,0))
        left = F(sum(dot(diff(w(x),w(y)),diff(x,y))**2
                     for x,y in product(points, repeat=2)),len(points)**2)
        tr = sum(M[i][i] for i in range(3))
        right = (2*avg(dot(w(x),x)**2 for x in points) + 2*tr**2 +
                 2*F(8,3)*avg(dot(w(x),w(x)) for x in points) +
                 2*sum(dot(row,row) for row in M))
        self.assertEqual(left,right)


if __name__ == "__main__":
    unittest.main()
