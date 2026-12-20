"""Offline regression tests for research/GESE_CELL_TEST.md."""
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_cell_test as s


class CellSelection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cells={k:s.Geometry(k) for k in s.SELECT+s.MORE}

    def test_inventory(self):
        self.assertEqual(s.fingerprints(),s.SHA)
        self.assertEqual([s.rank_from_certificates(k) for k in self.cells],
                         [0,6,0,6,5,6,0,2])
        for k,v in self.cells.items():
            self.assertEqual(v.t.lengths,s.graph(k).lengths)
            self.assertEqual(v.t.J,s.graph(k).J)
            self.assertEqual(v.t.degree,s.graph(k).degree)
            self.assertEqual(v.shell("GeSe",2000,2700),4)
            self.assertEqual(v.shell("GeGe",2000,2700),0)
            self.assertEqual(v.shell("SeSe",2000,2700),2-Q(4*v.t.g,v.t.se))
            self.assertEqual(v.t.ES,24)

    def test_fixed_ge_positions(self):
        x,y=[self.cells[k] for k in s.SELECT[:2]]
        self.assertEqual(s.contrast(x,y),((0,10),(8,0),(5,0),False,(True,False,False)))
        self.assertTrue(all(x.pos[i]==y.pos[i] for i in x.t.ge))
        self.assertEqual(x.t.se_fractions(),tuple(Q(v,304) for v in (105,81,24)))
        self.assertEqual(x.t.next_ge,{0:41,1:50,2:14})
        self.assertEqual([z.t.degree[4] for z in (x,y)],[11,9])
        self.assertEqual([z.bridge_shell(0,3400) for z in (x,y)],[(4,12,0),(3,12,1)])
        self.assertEqual([z.bridge_shell(3400,3800) for z in (x,y)],[(17,0,2)]*2)

    def test_same_three_substitutions(self):
        x,y=[self.cells[k] for k in s.SELECT[2:4]]
        self.assertEqual(s.contrast(x,y),((3,6),(6,3),(4,0),False,(False,False,False)))
        self.assertEqual(x.t.ge-s.graph("000000").ge,{117,252,366})
        self.assertEqual([z.t.degree[4] for z in (x,y)],[14,14])
        self.assertEqual([z.t.degree[2] for z in (x,y)],[23,27])
        self.assertEqual([tuple(z.count(p,0,4000) for p in s.TAGS) for z in (x,y)],
                         [(61,583,1105),(59,580,1109)])

    def test_two_ball_counterexample(self):
        x,y=[self.cells[k] for k in s.MORE]
        self.assertEqual(s.contrast(x,y),((1,2),(2,1),(0,0),True,(False,False,False)))
        self.assertEqual(len(x.t.radius2()),14)
        self.assertEqual(x.t.radius2(),y.t.radius2())
        self.assertEqual(x.t.stars(),y.t.stars())
        self.assertEqual(len(x.t.stars()),33)
        self.assertEqual([z.t.walks() for z in (x,y)],[566,565])

    def test_all_local_observations(self):
        self.assertEqual(s.scan()[0],{0:8,2:12,4:6,5:16,6:174})
        with self.assertRaises(ValueError):
            s.classify((0,0,0))
        self.assertEqual(len(s.grouped()),16)
        self.assertEqual(len(s.grouped(walks=True)),164)
        self.assertEqual(len(s.grouped(walks=False)),176)
        for k in s.geo.codes():
            z=s.graph(k)
            self.assertEqual(z.walks(),sum(m*(i-1)*(j-1) for (i,j),m in z.J.items()))
            self.assertEqual(z.walks(True),sum(m*(z.paths[i]-m)*(z.paths[j]-m)
                             for (i,j,g),m in z.bridge.items()))
            self.assertEqual(s.classify(z.signature()),s.rank_from_certificates(k))

    def test_bath_shells(self):
        d=s.radial()
        self.assertAlmostEqual(d["GeGe"][3],1.9197823034)
        self.assertAlmostEqual(d["SeSe"][1],.06880371562)
        self.assertAlmostEqual(d["SeSe"][2],.2869463330)
        self.assertAlmostEqual(d["SeSe"][4],.18036113938)
        for k,n,p,m in zip(s.SELECT[:2],[247,249],[129,128],[0,1]):
            v=self.cells[k]
            self.assertEqual(len(v.SS_close),n)
            self.assertEqual(v.count("SeSe",2914,2916),p)
            self.assertEqual(v.near_common_neighbour(),m)
            self.assertGreater(v.mz("SeSe"),1.463)
            self.assertLess(v.mz("SeSe"),1.464)

    def test_all_edited_positions_ignored(self):
        v=s.fixed_contacts()
        self.assertEqual(len(v.SS_close),201)
        self.assertGreater(v.short_lower(Q(".08")),Q(".6165"))
        self.assertEqual(v.must_move(Q(".04"),s.upper(10,Q(".1"))),4)

    def test_certificate_and_translation_stability(self):
        loose=s.upper(10,Q(".1"))
        tight=s.upper(1,Q(".01"))
        self.assertLess(loose,Q(".564"))
        self.assertLess(tight,Q(".286"))
        for k,n in zip(s.SELECT[:2],[0,1]):
            v=self.cells[k]
            self.assertLess(float(v.short_lower(Q(0))),v.mz("SeSe"))
            self.assertGreater(v.short_lower(Q(".10")),Q(".633"))
            self.assertGreater(v.short_lower(Q(".16")),Q(".323"))
            for u,minimum in [(loose,28),(tight,50)]:
                self.assertEqual(v.must_move(Q(".02"),u),minimum+n)
            self.assertEqual(v.must_move(Q(".05"),loose),6+n)
            self.assertEqual(v.must_move(Q(".08"),tight),6+n)


if __name__=="__main__":
    unittest.main()
