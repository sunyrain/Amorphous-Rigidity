"""Finite closure checks for the original long-chain Ge addition law."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import composition_onset_original as o


class Original(unittest.TestCase):
    def test_all_forests(self):
        self.assertEqual(o.finite(),{
            'off':(3502,20990,20990),'on':(5397,32392,32376),
            'omit117':(49,307,288),'omit252':(32,194,186),
            'omit366':(39,239,228)})

    def test_chemistry(self):
        t=o.t
        self.assertEqual(o.SWITCHES,(117,252,366))
        for w in o.SWITCHES:
            raw=[(o.neg(g),u,len(block))for u,v,g,block in t.effective(t.LONG) if v==w]
            self.assertEqual(len(raw),2)
            self.assertEqual(sorted(raw),[(q,u,4)for q,u in o.events()[w]])
        self.assertEqual([(u,v,g,len(block))for u,v,g,block in t.effective(t.LONG)
                           if v not in o.SWITCHES],list(o.base()))
        from itertools import product
        for digits in product("02",repeat=3):
            code="".join(digits)+"000"
            k=digits.count("2")
            _,ge,_,adj=t.m.atom_data(code)
            h=Counter(len(path)-2 for path in t.m.lr.chains(ge,adj))
            self.assertEqual(len(ge),76+k)
            self.assertEqual(sum(max(0,l-5)*m for l,m in h.items()),27-3*k)
        for D,word in o.cp.choices().items():
            self.assertEqual(sum(len(o.cp.chain_points(i,s))-2 for i,s in zip(o.cp.R,word)),55+D)

    def test_bounds(self):
        self.assertEqual(o.rank_bounds(380,0),(1110,1110))
        self.assertEqual(o.rank_bounds(395,1),(1152,1152))
        self.assertEqual(o.rank_bounds(388,F(8,15)),(F(5662,5),F(5669,5)))
        self.assertGreater(o.endpoints_interval(380)[0],.20)
        self.assertLess(o.endpoints_interval(395)[1],.20)
        self.assertGreater(F(33,395),F(30,380))


if __name__=='__main__':
    unittest.main()
