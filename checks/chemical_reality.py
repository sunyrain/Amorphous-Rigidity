"""Exact lower and upper certificates for conditional NMR and Raman tests."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_reality as cr


class RealityTests(unittest.TestCase):
    def test_one_sample(self):
        self.assertEqual(cr.single_q(6), (F(74, 213), F(39, 100)))
        refs = (F(43, 8), F(2195, 287), F(1328, 101), F(1912, 99))
        for (q, phi), ref0, ref1 in zip(cr.RECIPES.values(), refs[::2], refs[1::2]):
            for theta, opt in enumerate((ref0, ref1)):
                d, v, gains = cr.gain_witness(q, phi, theta)
                self.assertEqual(d, opt)
                a = q-theta*phi
                p = cr.norm([j*l for j, l in zip(gains, (q, 1-q-a, a))])
                self.assertEqual(p, v)
                self.assertEqual(cr.tv_pp(v, cr.OBS[20]), opt)
                self.assertGreaterEqual(gains[0], max(gains))
                self.assertLessEqual(gains[2], F(5, 4)*gains[1])
        self.assertEqual(cr.chemistry_shift(13), F(967, 87))
        self.assertEqual(cr.chemistry_shift(13, F(1,2)), F(1693, 173))

    def test_extreme_coefficients(self):
        # For all 0<=d<=8.3, 0<=dx<=0.5, first bound r from row 23.
        d = F(83, 10)
        rlow = 90*(30-d)/(65*(47+d))
        shigh = (54*(49+d)-119*(31-d)*rlow)/(F(65,2)*(20-d))
        self.assertLess(15*shigh, 90)  # x=23 always smallest coefficient at q
        # If B_13>A_13 then s/r>122/35. The bounds on r contradict.
        upper = 54*(49+d)/(119*(51-d))
        lower = 90*(30-d)/(65*(47+d)-F(575,2)*F(122,35))
        self.assertLess(upper, lower)
        # Row 5 has maximal coefficient at a for the unrestricted lower bounds.
        d = F(54, 10)
        cut = F(340, 155)
        upper = 54*(49+d)/(119*(31-d)+650*cut)
        lower = 90*(30-d)/(65*(47+d)-F(575,2)*cut)
        self.assertLess(upper, lower)
        self.assertLess(173*(4+d)*700, 675*119*(31-d))

    def test_pp_brackets(self):
        # Lower certificate is dual, upper one gives explicit corrected intensities.
        cases = ((0, (5348574, 5390258, 8213659)),
                 (F(1, 2), (3982649, 4098730, 6801486)))
        for dx, lo in cases:
            for k, n in zip((None, F(186, 307), F(14, 9)), lo):
                a, b = F(n, 10**6), F(n+1, 10**6)
                self.assertEqual(cr.bracket(dx, k), (a, b))
                x, y = 13+dx, 23-dx
                r, s, _ = cr.transferred(a, dx)
                self.assertEqual((200-6*x)*(31-a)*r+(100-5*x)*20*s, 4*x*(49+a))
                self.assertEqual((200-6*y)*(47+a)*r-(5*y-100)*23*s, 4*y*(30-a))
                if k is None:
                    z = 5-dx
                    self.assertLess((200-6*z)*(4+a)*r+(100-5*z)*9*s, 4*z*(87-a))
                else:
                    self.assertGreater(100*k*r/(s*(1+r)+k*r), 24+a)
                cert = cr.feasible_witness(b, dx, k)
                r, s, _ = cr.transferred(b, dx)
                for X, (Y, p, true) in cert.items():
                    self.assertLessEqual(abs(X-Y), dx)
                    self.assertEqual(sum(true), 100)
                    self.assertGreaterEqual(min(true), 0)
                    self.assertEqual(true[1]+2*true[2], F(400*Y, 100-Y))
                    self.assertEqual(p, cr.norm([true[0], true[1]/s, true[2]/r]))
                    self.assertLessEqual(cr.tv_pp(p, cr.OBS[X]), b)
                if k is not None:
                    self.assertEqual(cert[20][2][1]/cert[20][2][0], k)
        self.assertEqual(cr.chain_bound(), F(577, 2000))
        self.assertGreater(1/(2+cr.transferred(6, F(1,2))[2]), F(3077, 10000))

    def test_same_short_counts(self):
        for L in (6, 12, 100):
            V = L**3
            vals = []
            for t in (-3*V, 0, 3*V):
                counts = cr.exchange(V, t)
                self.assertGreaterEqual(min(counts), 0)
                self.assertEqual(sum(counts), 400*V)
                self.assertEqual(sum(n*j for j,n in enumerate(counts, 1)), 800*V)
                # Direct endpoint, mixed, interior, six-string counts on words.
                out = [0]*4
                for j,n in enumerate(counts, 1):
                    word = 'G'+'S'*j+'G'
                    for i in range(1, j+1):
                        out[(word[i-1]+word[i+1]).count('G')] += n
                        out[3] += n*(word[i:i+6] == 'S'*6)
                self.assertEqual(out[3]-40*V, 3*t)
                vals.append(tuple(out[:3]))
            self.assertEqual(len(set(vals)), 1)
            self.assertEqual(vals[0][0], vals[0][2])

    def test_raman(self):
        self.assertEqual(cr.raman_bound(), F(52,259))
        self.assertEqual(cr.raman_bound()/F(2,7), F(26,37))
        self.assertEqual(cr.raman_bound(F(165,1000)), F(2,7))
        self.assertEqual(cr.raman_bound(missed_pairs=F(11,100)), F(2,7))
        self.assertLess(F(40,267), cr.raman_bound())
        self.assertLess(cr.raman_bound(), F(2,7))
        # Exclusive Ge-site odds fail to exclude either.
        for q, phi in cr.RECIPES.values():
            odds = 4*phi/(1-4*phi)
            self.assertLess(F(1,3)*F(29,71), odds)
            self.assertLess(odds, F(4,7)*F(39,61))


if __name__ == '__main__':
    unittest.main()
