"""Check the rank witnesses and the two coexisting conformations of Sec. 102."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import pure_bridge_noise as pn
from research import critical_mechanics as cm
from research import diamond_geometry as dg


def endpoints():
    """Integers in units of 1/(237 * 10^8) Angstrom."""
    s = 237 * dg.S
    origin = (0, 0, 0)
    root = (237 * dg.D,)*3
    z = (64570748, 213936769, 78934640)
    ordinary = [cm.scale(237, q) for q in dg.SEEDS['scan'][1:3]]
    near = [cm.scale(237, z), cm.scale(472, z)]
    sites = {dg.A: origin, dg.B: root}
    arms = [[], []]
    for i in range(4):
        d = dg.transform(i, root)
        for k, pair in enumerate((ordinary, near)):
            x, y = [dg.transform(i, q) for q in pair]
            sites[i,k,0] = x
            sites[i,k,1] = y
            arms[0].append(x)
            arms[1].append(dg.sub(y, d))
    return s, sites, arms


def table():
    s, sites, _ = endpoints()
    # Same nominal cell, and all other gains up to infinity norm two.
    pairs = list(sites.items())
    count, bonds, low = 0, 0, (10*s)**2
    for inc in product(range(-2,3), repeat=3):
        if inc < (0,0,0):
            continue
        trans = cm.scale(237,dg.lattice(inc))
        same = inc == (0,0,0)
        for si, (i,x) in enumerate(pairs):
            for sj,(j,y) in enumerate(pairs):
                if same and (si >= sj or (len(i)==len(j)==3
                                          and i[0]==j[0] and i[1]!=j[1])):
                    continue
                z = dg.sub(dg.add(y,trans),x)
                d2 = dg.dot(z,z)
                length = None
                if same and len(i)==len(j)==3 and i[:2]==j[:2]:
                    length = 235
                for u,v,offset in [(i,j,inc),(j,i,tuple(-t for t in inc))]:
                    if len(v)==3:
                        if u == dg.A and same and v[2]==0:
                            length=237
                        if u == dg.B and offset == dg.OFF[v[0]] and v[2]==1:
                            length=237
                if length:
                    bonds += 1
                    assert ((length*1000000-3)*s)**2 < d2*10**16 < ((length*1000000+3)*s)**2
                else:
                    count += 1
                    low = min(low,d2)
    return bonds,count,F(low,s*s)


class PureBridgeNoise(unittest.TestCase):
    def test_two_prime_witnesses(self):
        for p in (1009,101):
            self.assertEqual(pn.verify(p), (((5,8),(6,15,18)),87,17637))

    def test_generators_at_axis_specializations(self):
        x,y = (7,-2,1,6), (3,9,-8,4)
        b = pn.B[0]
        for u in (1, 4, 9):
            alpha, beta = (-u,1,3,4), (5,-u,7,8)
            def val(x,y):
                return tuple(dg.dot(alpha,x)*a + dg.dot(beta,y)*b0 + u*c
                             for a,b0,c in zip(pn.wedge(pn.A,y),pn.wedge(x,b),pn.wedge(x,y)))
            self.assertTrue(all(pn.fourform(i,j,val(x,y))==0 for i,j in
                                ((pn.A,x),(x,y),(y,b))))
            self.assertEqual(val(pn.A,y), cm.scale(dg.dot(beta,y),pn.wedge(pn.A,b)))
            self.assertEqual(val(x,b), cm.scale(dg.dot(alpha,x),pn.wedge(pn.A,b)))

    def test_all_images_and_stars(self):
        bonds, count, low = table()
        self.assertEqual(bonds, 24)
        self.assertGreater(count, 19000)
        self.assertGreater(low, F(2782,1000)**2)
        s, sites, arms = endpoints()
        self.assertTrue(all(dg.dot(x,x) < (5*s)**2 for x in sites.values()))
        for stars in arms:
            for i,j,k in combinations(range(8),3):
                if i//2<j//2<k//2:
                    self.assertGreater(abs(dg.det([stars[i],stars[j],stars[k]]))*10, 26*s**3)
        x,y=sites[0,1,0],sites[0,1,1]
        self.assertEqual(cm.scale(472,x), cm.scale(237,y))
        normal=dg.cross(y,sites[dg.B])
        self.assertGreater(dg.dot(normal,normal),100*s**4)

    def test_background_stress(self):
        _,_,shear,jac,r = cm.certificate(dg.SEEDS['scan'])
        self.assertEqual(r,12)
        self.assertGreater(abs(shear),21)
        self.assertGreater(min(map(abs,jac)),F(1,5))


if __name__ == '__main__':
    unittest.main()
