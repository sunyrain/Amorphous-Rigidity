"""Check the Q/P weak-force classification. -v for individual results.
--full additionally verifies every large-patch singular-value bound.
"""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import weak_gese as w
from research import weak_gese_periodic as pure

FULL="--full" in sys.argv
if FULL:sys.argv.remove("--full")
if not __debug__:raise SystemExit("Assertions must be enabled")


class WeakGese(unittest.TestCase):
    def test_geometry_and_torsions(self):
        self.assertEqual(w.verify_geometry(),
                         dict(GSGS=602,SGSS=264,GSSS=74,SSSS=64,GSSG=8))
        self.assertEqual(sum(len(t)-5 for t in w.LONG.values()),27)
        self.assertEqual([len(w.contacts(x)) for x in w.BASE],[72,252])
        self.assertEqual(len(w.GOOD),3)

    def test_last_obstructions(self):
        self.assertEqual(tuple(d//10**9 for d in w.barriers("SS")),
                         (3436559477291282,3438520961903238,3440553952020390,
                          3442287923854542,3443942235324557,3445178501767061,
                          3460601436756397))
        self.assertEqual(tuple(d//10**9 for d in w.barriers("GS")),
                         (5020308939775100,))
        for name,r in (("SS",3460601),("GS",5020308)):
            v=w.barriers(name)[-1]
            self.assertLess((r*10**6+10)*10**12,v)
            self.assertLess(v,((r+1)*10**6-10)*10**12)

    def test_lifted_patch_data(self):
        self.assertEqual(w.mechanical(FULL),{
            "Q":(45,30),"P":(45,30),"SS":(215,207),"GS":(256,207),
            "free-SS":(1544,5152,4626,(651,683,543)),
            "free-GS":(836,2968,2502,(215,135,235)),
            "free-SSSS":(1667,5369,4995,(680,639,623)),
            "free-GSSS":(2247,7267,6735,(955,839,910)),
            "free-SGSS":(1749,6415,5241,(597,512,577)),
            "free-GSGS":(1441,6819,4317,(517,479,506)),
        })

    def test_pure_q(self):
        self.assertEqual(pure.loaded([]),1192)
        self.assertEqual(pure.sparse(),(6,27))
        for mode,skip,d in (("all",False,3283315384051423),("SS",False,3305671039360477),
                            ("GS",False,3366167932108750),("GG",False,4423540456851243),
                            ("all",True,3289986507662541)):
            self.assertEqual(pure.six(mode,skip)[-1][0]//10**9,d)
        self.assertEqual(pure.loaded([e for e,_,_ in pure.PATHS["GSSG"]]),1200)


if __name__=="__main__":unittest.main()
