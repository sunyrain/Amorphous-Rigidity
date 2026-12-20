"""Independent checks of the 90L contact and intermediate-distance certificates."""
from collections import Counter
from csv import DictReader
from fractions import Fraction as F
from itertools import product
import json
from math import pi, sin, cos, dist, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import chemical_exchange_scattering as sg


def float_observation(b, lam):
    """Direct double-precision Fourier weights, without chemical_shell helpers."""
    with (ROOT/'research/data/gese_range_bt.csv').open() as f:
        raw = list(DictReader(f))
    A = 23.5/4
    def weight(n, u):
        k = n*.05
        t = k/(2*A)
        B = ((2-t)**3-4*max(0,1-t)**3)/6
        D = (4*max(0,1-t)**2-(2-t)**2)/2
        return k*.05*(2/A)*(u*B*sin(k*u)-D*cos(k*u)/(2*A))
    terms = [weight(n,b)-lam*weight(n,1) for n in range(1,471)]
    assert max(terms[:6]) < 0
    base = (4*pi*pi*.03359/A)*(2*(b*b-lam)/3+(1-lam)/(2*A*A))
    return (base+sum((float(row['NN'])-1)*w for row,w in zip(raw,terms[6:])),
            sum(abs(w)*float(row['dNN']) for row,w in zip(raw,terms[6:])),
            -sum(terms[:6]))


def directed(m):
    """Unfold layers using the original integer positions directly."""
    a = json.loads((ROOT/'research/data/chemical_exchange_geometry.json').read_text())
    T = (a['T1'], a['T2'], a[m]['T3'])
    X = a[m]['positions']
    for i,j,k in product(range(-3,4),range(-3,4),range(-2,3)):
        move = [i*x+j*y+k*z for x,y,z in zip(*T)]
        for src,x in X.items():
            for dst,y in X.items():
                v = tuple(j+k-i for i,j,k in zip(x,y,move))
                if not any(v):
                    continue
                yield src,dst,(i,j,k),sqrt(sum(h*h for h in v))/1.e8


class ScatteringTests(unittest.TestCase):
    def test_data(self):
        for b,lam in [(3,9),(7.5,54)]:
            expected = float_observation(b,lam)
            got = sg.measured(F(b))
            for a,c in zip(expected,got):
                self.assertAlmostEqual(a,float(c),places=10)
        self.assertLess(sg.upper(sg.C3), F('.42662'))
        self.assertLess(sg.upper(sg.C3,first=True), F('.30957'))
        self.assertLess(sg.upper(sg.C75), F('10.13045'))
        self.assertLess(sg.upper(sg.C75,first=True), F('9.42813'))

    def test_exact_counts_and_independent_float_bound(self):
        total = {3:0.,7.5:0.}
        for m,n,expected in [('D6',20,(22,46)),('R6',20,(4,8)),('R5',49,(4,6))]:
            inside,local = 0,0
            for src,dst,off,r in directed(m):
                h = abs(off[2])
                if 2.9<=r<=3.1 and h==0:
                    local += 1
                    inside += not any(off)
                for b,u,v in [(3,2.9,3.32),(7.5,7.1,7.9)]:
                    if not u<=r<=v:
                        continue
                    y = (23.5/4)**2*((abs(r-b)+.0012)**2+.0096*(
                        1+2*max(0,1-b/(r+.0012))))
                    total[b] += (n-h)/1000*max(0,1-y/6+y*y/120-y**3/5040)**4
            self.assertEqual((inside,local),expected)
        self.assertEqual(sg.count3('cell')[1],F(179,250))
        self.assertEqual(sg.count3()[1],F(687,500))
        for b,w in total.items():
            cert = sum(sg.lower(F(b)).values())
            self.assertLessEqual(float(cert),w)
            self.assertAlmostEqual(float(cert),w,places=5)
        self.assertGreater(sg.contact_factor(),F('.61717'))
        self.assertLess(sg.upper(sg.C3)/sg.contact_factor(),F('.69124'))
        self.assertGreater(sg.contact_factor(eps=F('.09'))*F('1.374'),sg.upper(sg.C3))

    def test_one_sided_sensitivity(self):
        for b,v in [(sg.C3,'1.3761'),(sg.C75,'11.3904')]:
            q = sum(sg.lower(b).values())
            self.assertGreater(q, F(v))
            self.assertLess(sg.upper(b,5,10**7),q)
            self.assertGreater(sum(sg.lower(b,L=10).values()),q)
        self.assertLess(sg.upper(sg.C3),sum(sg.lower(sg.C3,'relative','cell').values()))
        self.assertLess(sg.upper(sg.C3,first=True),
                        sum(sg.lower(sg.C3,'correlated','plane').values()))
        self.assertGreater(sg.same_slot(), F('4.74'))

    def test_minor(self):
        # P'' >= 0 on [0,10], P' < 0 everywhere, P(10)<0.
        self.assertLess(F(1,60)**2,4*F(1,6)*F(1,1680))
        self.assertGreater(F(1,60)-10*F(1,840),0)
        self.assertLess(1-F(10,6)+F(100,120)-F(1000,5040),0)
        for i in range(1,200):
            x = F(i,100)
            k = float(sg.AP)*sqrt(float(x))
            self.assertLessEqual(float(sg.minor(x)),(sin(k)/k)**4+1.e-14)
            for z in (F('.01'),F('.06'),F('.13'),F('.20')):
                self.assertGreaterEqual(sg.minor(x),sg.minor(z)-sg.slope(z)*(x-z))

    def test_deterministic(self):
        # Verify positive definiteness of the actual rational matrices by a
        # Schur complement, independently of the rounded bisection subroutine.
        T,P = sg.eg.load()
        count = Counter()
        for m in ('D6','R6','R5'):
            for pos in P[m].values():
                n,_,_,H = sg.plane_terms(m,pos,T,P)
                count[m] += n
                z = sg.eigen_upper(H)
                a,b,c = [z-H[i][i] for i in range(3)]
                u,v,w = -H[0][1],-H[0][2],-H[1][2]
                self.assertGreater(a,0)
                self.assertGreater(b-u*u/a,0)
                self.assertGreater((b-u*u/a)*(c-v*v/a)-(w-u*v/a)**2,0)
        self.assertEqual(count,{'D6':52,'R6':18,'R5':16})
        p,c,t = sg.deterministic()
        self.assertGreater(p,F('.30187'))
        self.assertGreater(c,F('.02522'))
        self.assertGreater(t,F('.32709'))
        self.assertGreater(t,sg.upper(sg.C3,first=True))


if __name__=='__main__':
    unittest.main()
