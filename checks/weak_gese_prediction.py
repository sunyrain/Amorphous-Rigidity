"""Local gauges, radial threshold and finite-k prediction inputs.

-v for details, --exact for the Arb algebraic/analytic checks, --torus for
the four 904-by-903 modular certificates (C++17), --six for the full
classification of all 28 selections (C++17 and python-flint).
"""
import gzip
from itertools import product
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import weak_gese_threshold as r
p,t,w=r.pred,r.t,r.w
EXACT="--exact" in sys.argv
TORUS="--torus" in sys.argv
ANY="--six" in sys.argv
if ANY:sys.argv.remove("--six")
if EXACT:sys.argv.remove("--exact")
if TORUS:sys.argv.remove("--torus")
if not __debug__:raise SystemExit("Assertions must be enabled")
RANKS={"A":(481,1854,1836),"G6":(377,1574,1556),
       "short":(517,2510,2492),"long":(407,1696,1678)}


class Prediction(unittest.TestCase):
    def test_contacts(self):
        self.assertEqual(p.certify(),{
            "A":(33,34,(18,17)),"SS":(31,32,(18,17)),"GS":(86,86,(18,18)),
            "A4":(30,31,(18,17)),"SS4":(28,29,(17,16))})
        self.assertEqual(len(p.pair_distances()),11331)
        self.assertEqual([p.outcome("A",h) for h in (3283316,3284606,3312000,3350000,3381630,3430000)],
                         [(27,27),(27,27),(26,26),(22,22),(18,17),(7,7)])
        self.assertEqual(p.pair_distances()["Q",p.first("A","Q")[0]]//10**9,
                         3311771796575947)
        self.assertEqual(r.pure.sparse(),(6,27))

    def test_lift_and_calibration_incidence(self):
        self.assertEqual(p.freeze(),(932,500))
        for i,j in product(("Q","P"),repeat=2):
            n=132+3*((i=="P")+(j=="P"))
            self.assertEqual(t.coarse(i,j),(n,435+2*(n-132),3*n-6))
        for name in ("Q","P"):
            M,d=w.pinned(name)
            self.assertEqual((len(M),d),(45,30))
            self.assertFalse(any(set(e[:2])&w.MOVED and set(e[:2])&w.INSIDE
                                 for e in w.graph(name)[0]))
            w.singular_bound(M,d)
            for i in w.MOVED:
                self.assertEqual(p.cluster().get(i),None)
        self.assertEqual(r.loaded("Q",frozenset(r.A6)),1018)
        self.assertEqual(r.loaded("P",frozenset()),1012)
        self.assertEqual(tuple(w.isqrt(w.norm2(w.distance(*e)))//10**9
                               for e in ((60,303,w.ZERO),r.LIMIT)),
                         (3283315384051423,3284605994632020))
        G=sorted([e for e,_,_ in w.graph("common")[1]["GSSG"]],
                 key=lambda e:w.norm2(w.distance(*e)))
        self.assertEqual(r.select("short")[0],set(G[:6]))
        self.assertEqual(r.select("long")[0],set(G[2:]))
        self.assertEqual(r.select("G6")[0],set(G[:3]+G[5:]))

    def test_symbols(self):
        records=json.loads(gzip.decompress(r.SUPPORT.read_bytes()))
        self.assertEqual(set(records),set(RANKS))
        with tempfile.TemporaryDirectory(prefix="weak-prediction-") as tmp:
            exe=r.build(tmp) if TORUS else None
            for name,target in RANKS.items():
                if TORUS:
                    self.assertEqual(r.verify(exe,name,records[name]),target)
                else:
                    _,m,n=r.payload(name,records[name])
                    self.assertEqual((m,n,n-18),target)

    @unittest.skipUnless(ANY,"--six for every GSSG choice")
    def test_all_six(self):
        from research import weak_gese_any_six as s
        self.assertEqual(len(s.SIX),28)
        self.assertEqual(s.verify(),(40,11138,27))

    @unittest.skipUnless(EXACT,"--exact for Arb restricted calibration")
    def test_calibration(self):
        self.assertLess(p.calibration(),1025.)

    @unittest.skipUnless(EXACT,"--exact for the sharp mixed threshold")
    def test_exact_radius(self):
        from research import weak_gese_exact as e
        self.assertEqual(e.verify(),((0,1,2,4),40,535,7))
        v=p.pair_distances()
        self.assertTrue(all(v["Q",edge]//10**18<=3283315 for edge in r.A6))
        self.assertEqual(v["P",e.PC]//10**18,2974557)
        for edge in r.A6-{e.CONTACT}:
            self.assertFalse(("P",edge) in v)
        self.assertFalse(("Q",e.PC) in v)


if __name__=="__main__":unittest.main()
