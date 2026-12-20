"""Checks for GESE_SELECTION.md. Offline, Python standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import gese_selection as s
from research import chain_ensemble as ce


class ParameterSelection(unittest.TestCase):
    def test_integrated_tails_and_ordinary_tail_crossing(self):
        for q,f in product([Q(".292"),Q(".325"),Q(".347"),Q(".402")],
                           [Q(0),Q(".05"),Q(".08"),Q(".11")]):
            w=ce.law_real(s.law(q,f))
            for k in range(5):
                self.assertEqual(sum(wi*max(0,i-k) for i,wi in enumerate(w)),
                                 s.excess(q,f,k))
        lo,hi=[ce.law_real(s.law(q,Q(".08"))) for q in (Q(".292"),Q(".325"))]
        self.assertGreater(hi[4],lo[4])
        self.assertGreater(hi[0],lo[0])

    def test_single_edge_convex_order(self):
        rng=random.Random(567)
        n=5
        edges=list(combinations(range(n),2))
        laws=[ce.law_real(s.law(q,Q(".08"))) for q in (Q(".292"),Q(".325"))]
        for _ in range(30):
            fixed=[rng.randrange(5) for _ in edges[1:]]
            caps=[rng.choice([5,6,7]) for _ in range(n)]
            def surplus(x):
                return max(sum(w for (a,b),w in zip(edges,[x]+fixed)
                               if bits[a] and bits[b])-sum(v*c for v,c in zip(bits,caps))
                           for bits in product((0,1),repeat=n))
            z=[surplus(i) for i in range(5)]
            slopes=[b-a for a,b in zip(z,z[1:])]
            self.assertEqual(slopes,sorted(slopes))
            self.assertGreaterEqual(min(slopes),0)
            a,b=[sum(t*v for t,v in zip(w,z)) for w in laws]
            self.assertLessEqual(a,b)

    def test_parameter_brackets_and_combined_polygon(self):
        phi,lam=s.crosscheck()
        self.assertEqual(phi,Q(310198129,8546307229))
        self.assertEqual(lam,Q(18458207229,8546307229))
        self.assertTrue(s.admissible(s.ALL,s.EPS,phi,lam))
        self.assertEqual(s.region(s.SIX)[:2],(0,Q(1,9)))
        self.assertLess(s.giant_size(),Q("-.00053"))

    def test_closed_form_preference(self):
        for t in s.SIX:
            for _,p,q in ce.CASES:
                lam=ce.bias(p,q)
                a,b=ce.predicted_q(Q(t,100),lam,p)
                self.assertLessEqual(s.preference(t,a,p),lam)
                self.assertGreaterEqual(s.preference(t,b,p),lam)
                self.assertGreaterEqual(a+Q(1,2**80)+s.constants(t)[1],p)

    def test_nominal_scan_and_nonconstant_phi(self):
        fits=[]
        fits7=[]
        for label,p,q in ce.CASES:
            lam=ce.bias(p,q)
            if s.admissible(s.SIX,s.EPS,p,lam):
                fits.append(label)
            if s.admissible(s.ALL,s.EPS,p,lam):
                fits7.append(label)
            if label in ("A","B"):
                self.assertTrue(s.admissible((5,),s.EPS,Q(".01"),lam))
                self.assertLess(Q(".01"),p)
        self.assertEqual(fits,["N","DN","A","B"])
        self.assertEqual(fits7,["N"])
        self.assertEqual(s.sensitivity(),Q(144606,72361))

    def test_held_out_20_percent(self):
        # No q20 input: the q25 lower bound and the geometric 10% cap alone.
        self.assertGreater(s.is_large(Q(".084354"),
                            s.preference(25,Q(".154"),Q(".084354"))),0)
        self.assertGreater(s.is_large(Q(1,9),
                            s.preference(30,Q(".041825"),Q(1,9))),0)


    def test_common_corner_fraction_still_ambiguous(self):
        self.assertEqual(s.corner_low(),24)
        for p in (Q(".09"),Q(".11")):
            q=p+Q(".223")
            self.assertTrue(s.admissible(s.SIX,s.EPS,p,ce.bias(p,q)))
            self.assertEqual(s.counts(20,p,q)[0],8*Q(".223"))
            if p==Q(".09"):
                self.assertGreater(s.small(q,p),0)
            else:
                self.assertGreater(s.lower(q,p),0)


    def test_next_nearest_sites_and_distinct_partners(self):
        q=Q(".325")
        a=s.next_shell(20,q)
        self.assertEqual(a,tuple(map(Q,(".1373125",".147875",".0398125"))))
        self.assertEqual(sum(a),q)
        for phi in (Q(".05"),Q(".11")):
            # Count on the full chain distribution via the tail identity.
            pmf=ce.law_real(s.law(q,phi))
            self.assertEqual(a[2],(Q(".5")-phi)*pmf[2])
            self.assertEqual(a[1],2*(Q(".5")-phi)*(pmf[0]+pmf[1]))
            self.assertEqual(s.ge4(phi,q),(1-4*phi)*pmf[4]**4)
        self.assertGreater(s.ge4(Q(".05"),q)-s.ge4(Q(".11"),q),Q(".0598"))
        self.assertEqual((s.ge4_cover(),s.ge4_cover(False)),(56,9))
        self.assertGreater(s.small(Q(".331995"),Q(".11")),0)
        self.assertGreater(s.ge4(Q(".11"),Q(".331995")),Q(".0587"))

    def test_peak_envelopes(self):
        examples=s.lower_examples()
        for tag,v in s.PEAKS:
            a=examples[tag]
            self.assertLess(a,Q(v))
            self.assertLess(Q(v)-a,Q(".01"))
            self.assertGreater(s.cover(tag,Q(v)),0)
        self.assertGreater(s.cover("T20",Q("2.22"),Q(".11")),0)
        self.assertGreater(s.cover("T25",Q("2.65"),Q(".07")),0)

    def test_peak_identity_including_one_extra_Se(self):
        for name,p,q in ce.CASES:
            lam=ce.bias(p,q)
            for t in (20,25):
                q0,q1=ce.predicted_q(Q(t,100),lam,p)
                z,_=s.constants(t)
                a=1-z
                for v in (q0,q1):
                    C,E,T=s.counts(t,p,v)
                    self.assertEqual(T,4-2*p/a-4*(z-v)/a)
                    self.assertEqual(C+E,T)
                    self.assertEqual(E,2*p/a)
            if name=="B":
                upper=s.counts(25,p,q1)[2]+2*(1-3*q0)**2
                self.assertLess(upper,Q("3.171"))

    def test_spectral_budget_and_ordinate_sensitivity(self):
        self.assertEqual(s.marker_check(20),(Q("580.66"),Q("593.81")))
        self.assertEqual(s.marker_check(25),(Q("513.552"),Q("529.352")))
        for t,margin in [(20,".0625"),(25,".0535")]:
            area=Q(s.FIG3[t][2][0])
            self.assertGreater(area-s.projected_cap(t),Q(margin))
            self.assertLess(area-s.projected_cap(t,Q("1.1")),Q(margin))
        # A synthetic flat profile checks that the extraction boxes cover
        # the nominal signal when linear interpolation crosses a missing run.
        obs={x:Q(500) for x in range(163,458) if not 270<x<292}
        gaps,longest,frac,m=s.trace_stats(obs)
        self.assertEqual((gaps,longest),(21,21))
        self.assertEqual(frac[1],Q(94,295))
        self.assertEqual(m[1],(Q("495.5")-310)/Q(".33"))
        for values in (frac,m):
            self.assertLess(values[0],values[1])
            self.assertLess(values[1],values[2])


if __name__=="__main__":
    unittest.main()
