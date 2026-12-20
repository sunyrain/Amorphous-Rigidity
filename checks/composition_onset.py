"""Finite witnesses for independent Ge substitutions and the onset interval."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import composition_onset as s


class Onset(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f=s.Geometry()

    def test_distances(self):
        f=self.f
        self.assertEqual((len(f.pos),len(f.bonds),len(f.incompatible)),(812,980,5457))
        self.assertEqual(f.distances(),(5542551780389,5555877577940,8855816328049))
        self.assertEqual(f.angles(),(1432,349205965175781050602400))
        self.assertEqual(f.star_check(),(567945325249839460,
                         (5161176071429738327,1501987779233446437,5798590198454032866)))
        for k in range(8):
            _,_,_,u,v,a,b=s.gateslots(k)
            for i,j in [(u,a),(v,b)]:
                self.assertLess(s.norm2(s.sub(f.pos[i],f.pos[j])),1730000**2)

    def test_rank(self):
        for p in [1000003,1000033]:
            self.assertTrue(all(p%a for a in range(2,1001)))
            self.assertEqual(self.f.ranks(p),{('body',564):1,('chain',9):12,
                    ('chain',11):22,('chain',13):19,('chain',15):19,
                    ('chain',17):19,('chain',19):7})

    def test_chain_options(self):
        for N in range(350,427):
            paths=self.f.composition(N)
            self.assertEqual(sum(map(len,paths)),N-230)
            self.assertEqual(sum(len(r)-5 for r in paths),N-340)
            for k in range(9):
                h=self.f.histogram(N,k)
                self.assertEqual([h[m] for m in (1,2,3)],[114+4*k,8-k,8-k])
                self.assertEqual(sum(max(0,l-2)*n for l,n in h.items()),N-266-k)

    def test_all_candidate_masks(self):
        # Check quotient valence for each complete mask. Arbitrary cross-cell
        # combinations also follow from the unique owner of each Ge arm.
        f=self.f
        for mask in product([0,1],repeat=8):
            live=set(range(388))
            ge=set(range(76))
            for k,state in enumerate(mask):
                if state:
                    w,l,r,u,v,a,b=s.gateslots(k)
                    live.difference_update((u,v))
                    live.update((a,b))
                    ge.add(w)
            self.assertEqual(len(live),388)
            for i in live:
                nbr=[j for j,g in f.adj[i] if j in live]
                self.assertEqual(len(nbr),4 if i in ge else 2)
                if i in ge:
                    self.assertFalse(ge.intersection(nbr))

    def test_onset(self):
        self.assertEqual(s.path_bound(6,216,1000,116),(402,116,998890222540))
        self.assertLess(s.bounds(3)[1],F(1,5))
        self.assertGreater(s.bounds(8)[0],F(1,5))
        self.assertEqual((76+3*F(8,15))/388,F(1,5))
        self.assertEqual((76+8*F(1,5))/388,F(1,5))
        self.assertLess(121*F(1,5)**3,1)


if __name__=='__main__':
    unittest.main()
