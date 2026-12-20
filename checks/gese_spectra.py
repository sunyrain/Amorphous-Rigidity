"""Independent extremal, feasibility, moment and sensitivity checks."""
from fractions import Fraction as Q
from itertools import product
from math import sqrt
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import gese_spectra as s


class ThermalTest(unittest.TestCase):
    def test_limits_over_recorded_grid(self):
        rows = s.matched_temperature_rows()
        self.assertEqual(rows["1.000"], ("4.81","5.30","6.30"))
        self.assertEqual(rows["1.080"], ("4.38","4.65","5.81"))
        for e in map(Q, ("0",".005",".01",".012",".02")):
            ll,rr = [],[]
            for t,row in rows.items():
                b = s.thermal_box(row,e)
                q = [(v-u)/(w-u) for u,v,w in product(*b)]
                ll.append((min(q),t))
                rr.append((max(q),t))
                self.assertEqual(s.share(b), (min(q),max(q)))
            self.assertEqual(s.common_share(e), (max(ll), min(rr)))
            self.assertEqual((max(ll)[1],min(rr)[1]), ("0.930","1.080"))
        lo,hi = s.relative_bracket()
        self.assertLess(Q(".01193871"),lo)
        self.assertLess(hi,Q(".01193872"))
        self.assertGreater(s.common_share(lo)[0][0],s.common_share(lo)[1][0])
        self.assertLessEqual(s.common_share(hi)[0][0],s.common_share(hi)[1][0])

    def test_sharp_extra_additive_allowance(self):
        eps = s.additive_breakpoint()
        self.assertEqual(eps,Q(391,6400))
        lower,upper = s.common_share(extra=eps)
        self.assertEqual(lower[0],Q(9,32))
        self.assertEqual(lower[0],upper[0])
        # Construct all 99 readings. Move the two endpoints together,
        # the center by the opposite amount. Span c-a stays positive.
        for row in s.matched_temperature_rows().values():
            a,b,c = map(Q,row)
            t = (b-a-lower[0]*(c-a))/2
            self.assertLessEqual(abs(t),eps+Q(".005"))
            self.assertEqual((b-t)-(a+t),lower[0]*((c+t)-(a+t)))
        upper_gap = s.common_share(extra=eps-Q(1,10**9))
        self.assertGreater(upper_gap[0][0],upper_gap[1][0])


class RoomTest(unittest.TestCase):
    def test_bounds_at_extreme_points(self):
        for e in map(Q, ("0",".005",".01")):
            y = min(v-(3*u+w)/4 for u,v,w in product(*s.yun_box(e)))
            g = min(u+w-2*v for u,v,w in product(*s.thermal_box(s.ROOM,e)))
            self.assertEqual((y,g),s.signs(e))
            self.assertEqual(y,Q(".0675")-Q("11.3525")*e)
            self.assertEqual(g,Q(".270")-Q("25.33")*e)
        self.assertEqual(s.signs(Q(".005")), (Q(".0107375"),Q(".14335")))
        f = s.witnesses()
        self.assertEqual(f[30]-2*f[25]+f[20],Q(".3625"))

    def test_power_bounds_from_all_composition_corners(self):
        for d,e in ((Q(".2"),Q()),(Q(".1"),Q(".0025")),(Q(".025"),Q(".005"))):
            ry,rg,t,gup,ylo = s.powers(d,e)
            self.assertEqual(ry,max((w-u)/(v-u) for u,v,w in product(*s.yun_box(e))))
            self.assertEqual(rg,min((w-u)/(v-u) for u,v,w in product(*s.thermal_box(s.ROOM,e))))
            positions = lambda triple: product(*[(z-d,z+d) for z in triple])
            self.assertLess(ry,min((w-u)/(v-u) for u,v,w in positions(s.Y_X)))
            self.assertGreater(rg,max((w-u)/(v-u) for u,v,w in positions(s.G_X)))
            self.assertEqual(gup,max((w-22-d)/(v-22-d) for u,v,w in positions(s.G_X)))
            self.assertEqual(ylo,min((w-t)/(v-t) for u,v,w in positions(s.Y_X)))
            self.assertLess(gup**4,rg**5)
            self.assertGreater(ylo**4,ry**5)


class SpectraTest(unittest.TestCase):
    def test_crossing_constructions(self):
        self.assertAlmostEqual(s.span(1),7+4*sqrt(3))
        for c in (1.01,2,10,100,600):
            b = sqrt(s.span(c))
            self.assertAlmostEqual(b+1/b, 2+sqrt(c)+1/sqrt(c))
            for u in (1/sqrt(c),1,sqrt(c)):
                self.assertAlmostEqual(b*s.contrast(u/b)+s.contrast(u*b),0,places=12)
        with self.assertRaises(ValueError):
            s.span(.1)
        self.assertEqual([x[2] for x in s.RHEO if Q(x[0])>=Q("17.5")], [1,1,1])

    def test_three_atom_measure(self):
        # Exact non-extremal measure with crossings at 1/2 and 2.
        r = Q(2)
        d = r+1/r
        h = {Q(1,6): Q(6), Q(1): Q(21,29), Q(6): Q(1)}
        for u in (1/r,r):
            self.assertEqual(sum(v*s.contrast(u*x) for x,v in h.items()),0)
        w = {x:x*v/((1+(r*x)**2)*(1+(x/r)**2)) for x,v in h.items()}
        m = [sum(v*x**i for x,v in w.items())/sum(w.values()) for i in range(4)]
        self.assertEqual(m[2]+d*m[1],1)
        self.assertEqual(m[3]-d*m[2],m[1])
        var = m[2]-m[1]**2
        u = (m[3]-m[1]*m[2])/var
        p = u*m[1]-m[2]
        self.assertEqual((u-d)*(u-d*p),(1+p)**2)
        self.assertGreaterEqual(u*u,(d+2)**2*p)
        self.assertGreater(max(h)/min(h),s.span(r*r))


if __name__ == "__main__":
    unittest.main()
