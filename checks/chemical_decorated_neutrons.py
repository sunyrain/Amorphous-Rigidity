"""Independent sanity checks and outward thresholds for Ge–Ge contrasts."""
from fractions import Fraction as F
from math import sin
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import chemical_decorated_neutrons as m
from research import chemical_decorated_geometry as geo


class Neutrons(unittest.TestCase):
    def test_partial_and_contrast(self):
        self.assertTrue(m.neutron()[1]>F("1.53061"))
        self.assertTrue(m.neutron(True)[1]>F("1.71240"))
        self.assertGreater(m.lower(),F(".89867"))
        self.assertGreater(m.lower(count=True),F("1.02534"))
        self.assertGreater(m.count_lower(),F("1.0184"))
        self.assertLess(m.ref.upper(),F("1.25243"))

    def test_intervals(self):
        # Independent trigonometric evaluations, auxiliary to rational proof.
        def h(x):
            return (sin(x)/x)**4 if x else 1.
        for flag,c,a,b,t,rate in [(False,3.4,3,4.25,3,2/3),(True,3.5,4,4.125,3.5,.4)]:
            for j,u in m.grid(flag).items():
                for s in (j/1000,(j+.5)/1000,(j+1)/1000):
                    e=h(a*(s-c))+h(a*(s+c))-rate*(h(t*(s-b))+h(t*(s+b)))
                    self.assertLessEqual(e,u/m.C+1e-14)
            peaks,near,far=m.far(flag)
            self.assertLess(near+far,F(".012" if flag else ".068"))

    def test_chemistry(self):
        for case in m.COUNTS:
            T,P,weights,g=m.geom(case)
            self.assertIn(g,[1500,2250])
            self.assertLess(max(m.site_cap(case).values()),4)
            for state in geo.STATES:
                label=state[0]
                if label not in weights:
                    continue
                slots=set()
                edge=0
                for names,z in geo.paths(state):
                    if len(names)==3:
                        if names[-1]=="DA1":
                            edge+=1
                        else:
                            slots.add((names[0],z))
                self.assertEqual(edge,2*int(label=="D"))
                self.assertEqual(slots,{(s,geo.mul(-1,geo.shift(i)))
                                 for s in m.SLOTS[label] for i in m.DIRECT[s]})
            self.assertGreater(m.positive(case,F(".12")),m.ref.upper())

    def test_inverse_thresholds(self):
        # Rounded *down*: counts, RMS, shifts and fraction shortened >0.2 A.
        limits={
            'balanced': ('0.3165','0.1168','0.475','0.35','0.163'),
            'scan': ('0.3178','0.1192','0.497','0.34','0.142'),
            'common_balanced': ('0.2960','0.1093','0.376','0.32','0.0989'),
            'common_scan': ('0.2828','0.1060','0.326','0.31','0.0600'),
        }
        for case,v in limits.items():
            rms,atom,near,delta,short=map(F,v)
            e,z,k=m.bounds(case)
            self.assertGreater(m.lower(),k+F(7,2)*z*rms**2)
            self.assertGreater(m.lower(),k+58*atom**2)
            self.assertGreater(m.lower(),k+F(7,2)*z*F(".2")**2+F("1.001")*near)
            self.assertGreater(m.lower(),m.bounds(case,delta)[2])
            self.assertGreater(m.lower(count=True),m.shrink_cap(case,F(".2"))+F(".995")*z*short)
            self.assertLessEqual(m.nominal(case),F(".776"))
            self.assertLess(m.bounds(case,0)[2],m.lower(scale=3))
            self.assertLess(m.bounds(case,F(".20"))[2],m.lower(scale=2))


if __name__=="__main__":
    unittest.main()
