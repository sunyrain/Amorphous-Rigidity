"""Tests of MATCHED_RADIUS.md (NumPy, SciPy, C++17)."""
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import matched_radius as r


class MatchedRadius(unittest.TestCase):
    def test_layer_incidence(self):
        for code in r.pg.DUO:
            matrix,cross,V,_,_ = r.r.setup(code,r.pg.MATCH)
            for i,(d,radius,terms) in enumerate(r.system(code)):
                row,shift = {},{}
                for x,jump in zip(d,terms):
                    for j,h,s in jump:
                        if x:
                            row[j] = row.get(j,0)+s*x
                            if h:
                                shift[j] = shift.get(j,0)+s*x
                self.assertEqual(row,matrix[i])
                self.assertEqual(shift,V[cross.index(i)] if i in cross else {})
                self.assertEqual(radius,2*r.ATOM+r.LAYER*(i in cross))

    def test_geometry_and_center(self):
        for code in r.pg.DUO:
            self.assertEqual(r.geometry(code),(14,23371))
            self.assertLessEqual(r.center(code)[1],50001*10**13)

    def test_three_squares(self):
        with tempfile.TemporaryDirectory(prefix="matched-radius-") as tmp:
            exe = r.build(tmp)
            for code,load,dim,bound in (("000000",False,1110,600000000),
                                        ("000100",False,1113,200000000),
                                        ("000100",True,1116,650000000)):
                with self.subTest(code=code,load=load):
                    result = r.verify(exe,code,load)
                    self.assertEqual(result["dimension"],dim)
                    self.assertLess(result["q_ppb"],bound)


if __name__=="__main__":
    unittest.main()
