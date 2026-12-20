"""Full torus rank certificates. Python standard library and C++17."""
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import torus_rank as t


class TorusRank(unittest.TestCase):
    def test_no_missing_monomial(self):
        for code in t.CASES:
            path = t.DATA/("torus_"+code+".json.gz")
            data = t.json.loads(t.gzip.decompress(path.read_bytes()))
            _,inc,m = t.bars(code,t.pg.COORDS,data["omit"])
            a,b,h = inc[0]
            with self.assertRaises(AssertionError):
                t.checked_support(code,inc+[(a,b,(10000,0,0))],m,data)
            data["dual"][0][3] += 1
            with self.assertRaises(AssertionError):
                t.checked_support(code,inc,m,data)

    def test_all_eleven(self):
        expected = {"000000":(527,610),"111000":(527,584),"000100":(1112,1102),
                    "222000":(1249,1239),"000011":(738,728)}
        with tempfile.TemporaryDirectory(prefix="torus-rank-") as tmp:
            exe = t.build(tmp)
            for source in (t.pg.COORDS,t.pg.PAIR,t.pg.MATCH,t.mr.CENTER):
                for code in t.CASES if source==t.pg.COORDS else t.pg.DUO:
                    with self.subTest(code=code,source=source.name):
                        rec = t.verify(exe,code,source)
                        self.assertEqual((rec["support"],rec["rank"]),expected[code])


if __name__=="__main__":
    unittest.main()
