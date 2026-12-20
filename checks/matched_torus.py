"""Checks for the matched pair in MATCHED_TORUS.md (NumPy, SciPy, C++17)."""
from fractions import Fraction
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import matched_torus as mt


class MatchedTorus(unittest.TestCase):
    def test_active_geometry(self):
        for code,m,n in [("000000",1113,1110),("000100",849,846)]:
            r,s,terms,axes,active,coords = mt.shifted(code)
            self.assertEqual((len(r),len(s)),(m,n))
            self.assertEqual(len(terms),len({(i,j) for i,j,k,x in terms}))
            self.assertEqual(len(active),m)
            self.assertTrue(all(sum(mt.INDEX[h])<=2 for i,j,h,x in terms))
            if axes is not None:
                self.assertEqual([axes.count(k) for k in range(3)],[282]*3)
            _,p = mt.mr.center(code)[0]
            self.assertTrue(all(abs(x-10**8*y)<=5*10**7
                            for v,w in zip(p,coords[1]) for x,y in zip(v,w)))

    def test_constants(self):
        ratio = Fraction(3,1)/Fraction(3,1000)
        soft = 6*10**7+50000*5000*ratio
        hard = 4*4*10**6+(4*800+2*4*(2500+800))*60000*ratio
        self.assertLess(soft,26*10**10)
        self.assertLess(hard,18*10**11)
        d = Fraction(301,10**15)
        self.assertLess(soft**2 * 16 * 3 * d**2,1)
        self.assertLess(hard**2 * 3 * d**2,1)

    def test_all_charts(self):
        with tempfile.TemporaryDirectory(prefix="matched-torus-") as tmp:
            exe = mt.build(tmp)
            for code in mt.pg.DUO:
                with self.subTest(code=code):
                    leaves,depth = map(int,mt.verify(exe,code).split())
                    self.assertGreaterEqual(leaves,8 if code=="000000" else 10)
                    self.assertLessEqual(depth,60)


if __name__=="__main__":
    unittest.main()
