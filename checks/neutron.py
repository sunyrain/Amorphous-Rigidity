"""Check the extracted Bath curves and both real and reciprocal diagnostics."""
from pathlib import Path
import sys
from math import pi, fsum, sin, isclose
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import bath_diagnostics as d


class BathChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.curves = d.read_data()

    def test_curve_registry(self):
        self.assertEqual(len(self.curves), 11)
        self.assertEqual(sum(map(len, self.curves.values())), 8566)
        for t, curve in self.curves.items():
            self.assertTrue(all(a[0]<b[0] for a,b in zip(curve, curve[1:])))
            if t.startswith('S'):
                self.assertTrue(all(e>0 for x,y,e in curve))
            else:
                self.assertTrue(all(e==0 for x,y,e in curve))

    def test_ge_coordination(self):
        x = d.pairs(self.curves['g3_GeGe'], 3, 2.88, 3.25)
        y = d.pairs(self.curves['g4_GeGe'], 4, 2.88, 3.20)
        self.assertAlmostEqual(x, .153484, 6)
        self.assertAlmostEqual(y, .034003, 6)
        self.assertAlmostEqual(d.pairs(self.curves['g4_GeSe'],4,2,2.7,'Se'),4.218741,6)

    def test_moment_minima_and_different_quadrature(self):
        curve = self.curves['g4_GeGe']
        a,b,c = d.es_extrema(curve, .08)
        self.assertAlmostEqual(d.pairs(curve,4,0.,a),.32,10)
        self.assertAlmostEqual(b,3.303096,6)
        self.assertAlmostEqual(c,.272288,6)
        # Midpoint rule poses an independent check of the piecewise primitive.
        terms = []
        for (l,y,_),(r,t,_) in zip(curve, curve[1:]):
            if l>=a:
                break
            h = (min(r,a)-l)/1000
            for i in range(1000):
                x = l+h*(i+.5)
                terms.append(h*x*x*(y+(t-y)*(x-l)/(r-l)))
        self.assertAlmostEqual(4*pi*.2*d.DENSITY[4]*fsum(terms),.32,7)

    def test_sine_periodization(self):
        period = 2*pi/d.DX
        for r in (.5, 2.65,3.04,3.28,3.58,4.5,8.,51.,119.):
            measured = -d.DX/pi*fsum(d.fft_derivative(i*d.DX)*sin(i*d.DX*r)
                                     for i in range(1,471))
            alias = fsum((r+j*period)*d.kernel(r+j*period) for j in range(-400,401))
            self.assertAlmostEqual(alias, measured, 11)

    def test_measurement_budgets(self):
        h,s,b,l = d.reciprocal(self.curves['S4_GeGe'],4)
        self.assertTrue(isclose(h, .06185199, abs_tol=1e-8))
        self.assertTrue(isclose(s, .03217842, abs_tol=1e-8))
        self.assertTrue(isclose(b, .49974535, abs_tol=1e-8))
        self.assertTrue(isclose(l, .00433279, abs_tol=1e-8))
        self.assertAlmostEqual(.32*d.sinc(.16*d.A)**4-h, .11246257, 8)
        for suffix in ('','_MD2','_MD4','_MD5'):
            curve = self.curves['g4_GeGe'+suffix]
            self.assertAlmostEqual(d.radial_window(curve,4),d.radial_window(curve,4,32),7)


if __name__ == '__main__':
    unittest.main(verbosity=2)
