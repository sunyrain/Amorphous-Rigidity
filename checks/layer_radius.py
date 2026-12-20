"""Exact acceptance tests for the seven explicit infinite-layer radii."""
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import layer_radius as r


class LayerRadius(unittest.TestCase):
    def test_signed_interval_arithmetic(self):
        gen = Random(309832)

        def endpoints(a):
            x,e = a
            return (Fraction(x-e,r.S),Fraction(x+e,r.S))

        for _ in range(90):
            a,b,c = [(gen.randrange(-3*r.S,3*r.S),gen.randrange(0,r.S//5))
                     for _ in range(3)]
            low,high = endpoints(r.submul(a,b,c))
            for x,y,z in product(endpoints(a),endpoints(b),endpoints(c)):
                self.assertTrue(low<=x-y*z<=high)
            if abs(b[0])>b[1]:
                low,high = endpoints(r.ratio(a,b))
                for x,y in product(endpoints(a),endpoints(b)):
                    self.assertTrue(low<=x/y<=high)

    def test_pivots_and_strict_positivity(self):
        b = r.solve([{1:-2},{0:3,1:7}],[0,1])
        for i,row in enumerate([[Fraction(7,6),Fraction(1,3)],
                                [Fraction(-1,2),Fraction(0)]]):
            for j,v in enumerate(row):
                x,e = b[i].get(j,r.ZERO)
                self.assertLessEqual(abs(x-r.S*r.U*v),e)
        self.assertTrue(r.positive_definite([[2,1,0],[1,2,-1],[0,-1,2]]))
        self.assertFalse(r.positive_definite([[1,3],[3,9]]))
        self.assertFalse(r.positive_definite([[1,3],[3,8]]))

    def test_both_laurent_ends(self):
        # Scalar transfer T=1, so the nominal reduced operator is the shift.
        zero = [[[0]],[[0]],[[0]]]
        transfer = ([[r.R]],zero,zero)
        trial = dict(left=[[r.P]],poly=[[[r.Z]],[[0]]],
                     origin=1,weights=[1,1,1])
        self.assertLess(r.validate(trial,transfer,100000,1)["q_ppb"],10**9)
        trial["poly"][1] = [[2*r.Z]]
        with self.assertRaises(AssertionError):
            r.validate(trial,transfer,100000,1)

    def test_refined_pair(self):
        self.assertEqual(isqrt(sum(x*x for x in r.PAIR_WITNESS)),10853)
        for code,expected in [("000000",(9800,995732639)),("000100",(10500,997838135))]:
            with self.subTest(code=code):
                out = r.verify(code,source=r.pg.PAIR)
                self.assertEqual((out["crossing"],out["chains"],out["local_ppm"]),
                                 (58,14,309210))
                self.assertEqual((out["radius_microangstrom"],out["q_ppb"]),expected)

    def test_five_certificates(self):
        expected = {"000000":(58,100000,900037273,341444),
                    "111000":(65,16800,995130643,960363),
                    "000100":(58,100000,550848163,341444),
                    "222000":(66,100000,420652867,807099),
                    "000011":(58,100000,220888362,341444)}
        self.assertEqual(set(expected),set(r.TARGET))
        self.assertEqual(r.EXTRA,15000)
        self.assertEqual(isqrt(sum(x*x for x in r.WITNESS)),17207)
        for code,facts in expected.items():
            with self.subTest(code=code):
                out = r.verify(code)
                self.assertEqual(out["chains"],14)
                self.assertEqual((out["crossing"],out["radius_microangstrom"],
                                  out["q_ppb"],out["local_ppm"]),facts)


if __name__=="__main__":
    unittest.main()
