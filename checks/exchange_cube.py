"""The 64-state family on a shared 3000-atom RMC coordinate list."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import exchange_cube as e


class ExchangeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results=e.stored()
        cls.counts=e.verify_all()

    def test_swaps(self):
        base=set(e.bonds('000000'))
        self.assertEqual(len(base),3600)
        for i in range(6):
            f='0'*i+'1'+'0'*(5-i)
            change=base^set(e.bonds(f))
            self.assertEqual(len(change),8 if i in (1,2) else 4)
            self.assertTrue(all(a>=600 and b>=600 for a,b in change))
        self.assertEqual(len(base^set(e.bonds('111111'))),32)
        self.assertEqual(len(set(e.bonds('pair0'))^set(e.bonds('pair6'))),8)

    def test_ge_shells_chemical_counts(self):
        hist,pairs=e.chains(e.bonds("000000"))
        self.assertEqual(sum(hist.values()),1200)
        self.assertEqual(sum(n*l for l,n in hist.items()),2400)
        self.assertEqual(sum(n*max(0,l-2) for l,n in hist.items()),747)
        self.assertEqual(pairs,Counter({1:643,2:52}))
        for counts in self.counts:
            self.assertEqual({counts[t] for t in e.NAMES},{(1901,2348,2354,2367)})

    def test_all_ranks(self):
        for t in self.results:
            self.assertEqual(len(t),74)
            self.assertEqual(e.check_families(t),
                             {1:63,2:1891,3:5755,4:2290,5:231,6:1})
            self.assertEqual(Counter(t[k][1] for k in e.NAMES),
                             Counter({0:1,1:6,2:15,3:20,4:15,5:6,6:1}))
            self.assertEqual([t['tri'+format(i,'03b')][1] for i in range(8)],
                             [0,3,2,5,1,4,3,6])

    def test_pair_intersections(self):
        for t in self.results:
            incomparable=0
            same_three=0
            for a,b in combinations(e.NAMES,2):
                r,j,H=t[a]
                s,k,G=t[b]
                self.assertEqual((r,s),(8838,8838))
                h=len(e.row_basis(G+H))
                self.assertEqual(h,min(6,j+k))
                incomparable+=h>max(j,k)
                same_three+=j==k==3 and h==6
            self.assertEqual((incomparable,same_three),(1891,190))


if __name__=='__main__':
    unittest.main()
