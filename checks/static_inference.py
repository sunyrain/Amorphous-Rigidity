"""Theorem 75. Rational interval checks and independent extremal witnesses."""
import unittest
from pathlib import Path
import sys
from fractions import Fraction as F
from random import Random

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import static_inference as s

try:
    from mpmath import mp
except ImportError:
    mp=None


class StaticData(unittest.TestCase):
    def test_worked_example(self):
        M,d=s.samples([(0,'1/4'),('1/3','1/2'),(1,'1/4')],['1/2'])
        self.assertEqual(d,[(F(1,2),F(42,65),F(43,130))])
        self.assertEqual(s.interval(M,d,1,a='1/4'),(F(9,52),F(31,92)))
        z=s.interval(M,d,1,L=2)
        self.assertEqual(z,(s.Root(F(27,52),-1,F(31,338)),F(31,92)))
        self.assertTrue(s.contains(z,F(1,4)))
        self.assertFalse(s.contains(z,F(216,1000)))
        self.assertTrue(s.contains(z,F(217,1000)))
        self.assertAlmostEqual(float(z[0]),.2163843125380073)

    def test_endpoints_and_impossible(self):
        for u in ([2],['1/7','1/2',4,100]):
            for K in (0,1,F(1,3)):
                M,d=s.samples([(0,K),(1,1-K)],u)
                self.assertEqual(s.interval(M,d,1,a='1/4'),(K,K))
                self.assertEqual(s.interval(M,d,1,L=1-K),(K,K))
                if K<1:
                    self.assertIsNone(s.interval(M,d,1,L=(1-K)/2))
                    self.assertIsNone(s.interval(M,d,'9/10',a='1/2'))
        for rule in ({'L':100},{'a':F(1,10)}):
            for A,B in [(5,0),(1,1),(0,1),(-1,0),(F(1,2),2),
                        (F(2,3),F(-1,3))]:
                self.assertIsNone(s.interval(1,[(1,A,B)],1,**rule))
        with self.assertRaises(ValueError):s.interval(1,[(2,1,0)]*2,1,L=1)
        with self.assertRaises(ValueError):s.interval(1,[(1,1,0)],1,a=1)

    def test_generated(self):
        rng=Random(123)
        for N in range(1,5):
            for j in range(16):
                K=F(rng.randrange(7),5)
                rates=[(F(x,17),F(rng.randrange(1,9),7))
                       for x in rng.sample(range(2,18),1+j%8)]
                u=[F(v,9) for v in rng.sample(range(1,26),N)]
                M,d=s.samples([(0,K)]+rates,u)
                L=sum(m/x for x,m in rates)
                w=s.interval(M,d,1,a=F(2,17))
                z=s.interval(M,d,1,L=L)
                self.assertTrue(s.contains(w,K) and s.contains(z,K))
                if len(rates)<N:
                    self.assertEqual(w,(K,K))
                    self.assertEqual(z,(K,K))
                self.assertLessEqual(float(w[1]-w[0]),
                    s.width_gap(float(M),u,F(2,17),1)+1.e-12)
                self.assertLessEqual(float(z[1])-float(z[0]),
                    s.width_inverse(float(M),u,1,float(L),False)+1.e-12)

    def test_increasing_frequency(self):
        for us in ([1],[1,3],[1,3,100]):
            fast=[x*2 for x in us]
            self.assertLess(s.width_gap(1,us,.01,1),s.width_gap(1,fast,.01,1))
            self.assertLess(s.width_inverse(1,us,1,100),
                            s.width_inverse(1,fast,1,100))

    def test_rational_ambiguity(self):
        # Alternating sign, arbitrarily near unit plateau. Check each
        # individual frequency as a pair of exact rational numbers.
        from math import prod
        for N in (1,2,4):
            us=[F(i+1,5) for i in range(N)]
            xs=[F(0),F(1,10**24)]+[F(j,2*N) for j in range(1,2*N+1)]
            weights=[-prod(t*t+u*u for u in us)/prod(t-x for x in xs if x!=t)
                     for t in xs]
            self.assertEqual(sum(weights),0)
            M=sum(weights[::2])
            P=[(x,w/M) for w,x in zip(weights,xs) if w>0]
            Q=[(x,-w/M) for w,x in zip(weights,xs) if w<0]
            self.assertEqual(s.samples(P,us),s.samples(Q,us))
            self.assertGreater(P[0][1],1-F(1,10**10))
            span=s.interval(*s.samples(P,us),1,a=xs[1])
            self.assertEqual(span,(0,P[0][1]))


def nodes(us,a,b,r=None):
    # Work on the imaginary w-axis, in y=atan(t). Integrate the phase
    # derivative explicitly. Interior simple zeros by monotone bisection.
    poles=[]
    for u in us:
        w=mp.sqrt((a-mp.j*u)/(b-mp.j*u))
        poles.extend([w,w.conjugate()])
    if r is not None:
        poles.append(1/r)
    def angle(y):
        t=mp.tan(y)
        return sum(2*(mp.atan((t-z.imag)/z.real)+mp.atan(z.imag/z.real))
                   for z in poles)
    xs=[a]
    for i in range(1,len(poles)):
        lo,hi=mp.mpf(0),mp.pi/2
        for _ in range(270):
            mid=(lo+hi)/2
            if angle(mid)<i*mp.pi:
                lo=mid
            else:
                hi=mid
        xs.append(a+(b-a)*mp.sin((lo+hi)/2)**2)
    return xs+[b]


def weights(us,xs,derivative=False):
    def q(t):
        return mp.fprod(t*t+u*u for u in us)
    if not derivative:
        return [-q(t)/mp.fprod(t-v for v in xs if v!=t) for t in xs]
    w=[-sum(1/v for v in xs[1:])]
    for t in xs[1:]:
        base=mp.fprod(-v/(t-v) for v in xs[1:] if v!=t)
        w.append(base*q(t)/(t*q(xs[0])))
    return w


@unittest.skipUnless(mp is not None,'High-precision checks use project mpmath.')
class SharpExamples(unittest.TestCase):
    def check_pair(self,us,P,Q,Kmin,Kmax):
        for mu in P,Q:
            self.assertTrue(all(m>0 and x>=0 for x,m in mu))
            self.assertLess(abs(sum(m for x,m in mu)-1),mp.mpf('1.e-58'))
        self.assertLess(abs(sum(m for x,m in Q if x==0)-Kmin),mp.mpf('1.e-58'))
        self.assertLess(abs(sum(m for x,m in P if x==0)-Kmax),mp.mpf('1.e-58'))
        for u in us:
            def z(mu):
                return sum(m*(mp.j*u)/(mp.j*u+x) for x,m in mu)
            self.assertLess(abs(z(P)-z(Q)),mp.mpf('1e-58'))

    def test_gap_witness(self):
        with mp.workdps(100):
            a,b=mp.mpf('.01'),mp.mpf(1)
            for data in [('1',),('.01','.02','.04'),('1','2','4','6.4')]:
                us=list(map(mp.mpf,data))
                xs=[mp.mpf(0)]+nodes(us,a,b)
                ws=weights(us,xs)
                h=sum(ws[::2])
                P=[(x,w/h) for x,w in zip(xs,ws) if w>0]
                Q=[(x,-w/h) for x,w in zip(xs,ws) if w<0]
                v=mp.sqrt(a/b)
                z=[mp.sqrt((a-mp.j*u)/(b-mp.j*u)) for u in us]
                eta=mp.fprod(abs((w-v)/(w+v))**2 for w in z)
                target=4*eta/(1+eta)**2
                self.check_pair(us,P,Q,0,target)
                self.assertAlmostEqual(float(target),
                         s.width_gap(1,list(map(float,us)),float(a),float(b)),places=13)

    def test_inverse_witness(self):
        with mp.workdps(100):
            for data,b0,L0,zero in [(('1',),1,'1.2',True),
                    (('.01','.02','.04'),1,'100',True),
                    (('1','2','4'),2,'1000',True),
                    (('2','5'),3,'.1',False),
                    (('2','5'),3,'1.1',False)]:
                a,b,L=mp.mpf(0),mp.mpf(b0),mp.mpf(L0)
                us=list(map(mp.mpf,data))
                T=sum(2*mp.sqrt(1+mp.j*b/u).real for u in us)
                y=b*L-1
                r=y/T if zero else max(mp.mpf(1),y/T)
                xs=nodes(us,a,b,r)
                ws=weights(us,xs,True)
                U=sum(w*x for w,x in zip(ws[1::2],xs[1::2]))
                V=sum(ws[1::2])
                self.assertLess(abs(U-(r+T)/r),mp.mpf('1e-58'))
                self.assertLess(abs(V-(r+T)*(1+T*r)/(r*b)),mp.mpf('1e-58'))
                delta=L/V
                Kmin=mp.mpf(0) if zero else 1-delta*U
                P=[(x,-w*x*delta) for x,w in zip(xs,ws) if x>0 and w<0]
                Q=[(x,w*x*delta) for x,w in zip(xs,ws) if w>0]
                P.append((a,Kmin+delta))
                if Kmin:
                    Q.append((a,Kmin))
                self.check_pair(us,P,Q,Kmin,Kmin+delta)
                self.assertAlmostEqual(float(delta),
                    s.width_inverse(1,list(map(float,us)),b0,float(L),zero),places=13)
                for mu in P,Q:
                    self.assertLessEqual(sum(m/x for x,m in mu if x>0),L+mp.mpf('1e-58'))


if __name__=='__main__':
    unittest.main()
