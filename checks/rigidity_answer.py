"""Algebraic checks for the rigidity question and the corrected 2.4 count.

All counts and threshold examples use fractions.  No empirical threshold is fit.
"""
from fractions import Fraction as Q
from itertools import product
import unittest
try:
    from .mixed_es import stats, measured
    from .shear_range import rates, raw_switch
except ImportError:
    from mixed_es import stats, measured
    from shear_range import rates, raw_switch


def lower(x,phi):
    return max(0,1+phi-(5+phi)*x)


def threshold(phi):
    return (1+phi)/(5+phi)


def target(x,phi,proportion=Q(7,10)):
    b=(1-x)/x
    return 1-Q(5,2)/b-proportion*phi/2


def fit(args,x,phi,q):
    # Solve directly, without taking the R->infinity limit.
    b=(1-x)/x
    def mismatch(p1,p2):
        g,n,nes,_,_=stats(*args,p1,p2)
        return (nes-phi*b*g,n[1]-(4-(1-q)*b)*g)
    c,d=mismatch(0,0)
    a1,b1=mismatch(1,0)
    a2,b2=mismatch(0,1)
    u,v=a1-c,b1-d
    w,z=a2-c,b2-d
    return (w*d-c*z)/(u*z-w*v),(v*c-u*d)/(u*z-w*v)


def active_prob(x,a):
    return 1-max(0,a-x)


def level_prob(x,b,l):
    return max(0,min(1,4**l*(x-b)-1))


class RigidityCheck(unittest.TestCase):
    def test_exact_infimum_numbers(self):
        phi=Q(2,25)
        self.assertEqual(threshold(0*phi),Q(1,5))
        self.assertEqual(threshold(phi),Q(27,127))
        self.assertEqual(2+2*threshold(phi),Q(308,127))
        self.assertEqual(target(Q(1,5),phi),Q(347,1000))
        self.assertEqual(target(threshold(phi),phi),Q(297,1000))
        for j,y in [(19,1148),(20,640),(21,132),(22,0)]:
            self.assertEqual(lower(Q(j,100),phi),Q(y,10000))

    def test_general_formula_and_exact_margins(self):
        env=rates(Q(107,8),Q(111,7))
        for phi,tau in product([Q(1,100),Q(2,25),Q(11,100),Q(1,5),Q(8,25)],
                               [Q(1,10),Q(7,10),Q(9,10)]):
            xf=threshold(phi)
            xl=(1+2*phi)/(6+2*phi)
            self.assertLess(xl,xf)
            self.assertLess(xf,Q(1,4))
            for x in [(xl+xf)/2,xf,(xf+Q(1,4))/2]:
                q=target(x,phi,tau)
                b=(1-x)/x
                self.assertTrue(0<2*b*(1-q)-5<phi*b)
                err=1
                for t in (10**6,10**8,10**10):
                    args=(t,t//100,51,1002,*env)
                    p1,p2=fit(args,x,phi,q)
                    self.assertTrue(0<p1<1-p2<1)
                    g,n,nes,L,f=measured(args,(p1,p2),x)
                    self.assertTrue(3<L<7)
                    mm,D=args[1:3]
                    h,e,i=env
                    B=mm*mm*e
                    al=i/e
                    bd,bf=B*p1,B*p2
                    bn=B-bd-bf
                    H=mm*h
                    Lc=128*(D*B+H)
                    defect=6*Lc-8*H+12*(mm-1)*h+(12-8*al)*bn+(10-12*al)*bd+(18-12*al)*bf
                    self.assertEqual(4*g-nes-stats(*args,p1,p2)[4],defect)
                    self.assertTrue(0<defect<=2350*D*B)
                    self.assertEqual(f,max(0,1+phi-(5+phi)*x+x*defect/g))
                    self.assertEqual(sum(n.values()),2*g)
                    self.assertEqual(sum(k*v for k,v in n.items()),b*g)
                    self.assertEqual(nes/(b*g),phi)
                    self.assertEqual((b*g-4*g+n[1])/(b*g),q)
                    self.assertGreaterEqual(f,lower(x,phi))
                    self.assertEqual(f+5*x-1-(1-x)*phi, f-(1+phi-(5+phi)*x))
                    if x>xf:
                        self.assertEqual(f,0)
                    else:
                        self.assertGreater(f,lower(x,phi))
                        self.assertLess(f-lower(x,phi),err)
                        err=f-lower(x,phi)
                        self.assertLess(err,Q(500*51,20*t+6))

    def test_same_path_three_targets(self):
        env=rates(Q(11),Q(13))
        args=(10**7,1000,43,1002,*env)
        phi=Q(2,25)
        last=None
        for j in range(190,221):
            x=Q(j,1000)
            q=target(x,phi)
            p1,p2=fit(args,x,phi,q)
            g,n,nes,L,f=measured(args,(p1,p2),x)
            self.assertTrue(min(n.values())>=0 and 3<L<7)
            self.assertLess(f-lower(x,phi),Q(1,10000))
            self.assertGreaterEqual(f,lower(x,phi))
            if last:
                self.assertLess(abs(last[0]-p1)+abs(last[1]-p2),Q(1,200))
            last=p1,p2

    def test_compensated_connected_forest(self):
        # In a finite tree with n vertices the leftover single component accounts
        # for the +1 correction after the full tree has been turned on.
        n=7
        tree=[(0,1),(1,2),(2,3),(2,4),(1,5),(1,6)]
        other=[(1,4),(2,6),(3,0),(5,4)]
        edges=tree+other
        for selected in product((0,1),repeat=n-1):
            main=selected+(0,)*len(other)
            self.assertEqual(raw_switch(n,edges,main,main),n)
        for extra in product((0,1),repeat=len(other)):
            main=(1,)*(n-1)+extra
            secondary=(1,)*(n-1)+(0,)*len(other)
            self.assertEqual(raw_switch(n,edges,main,secondary),n)

    def test_nested_activation(self):
        a,b=Q(197,1000),Q(211,1000)
        for j in range(1900,2200):
            x=Q(j,10000)
            self.assertEqual(active_prob(x,a)==1,x>=a)
            prob=[level_prob(x,b,l) for l in range(1,32)]
            self.assertTrue(all(0<=p<=1 for p in prob))
            if x<=b:self.assertFalse(any(prob))
            else:
                l=1+prob.index(1)
                self.assertTrue((x-b)/8<=Q(1,4**l)<=(x-b)/2)
            # One interval of positive slope at a time, so the intensity
            # of modified edges is Lipschitz even at the accumulation point.
            for y in [x+Q(1,100000),x+Q(7,1000)]:
                added=sum(Q(1,4**l)*(level_prob(y,b,l)-level_prob(x,b,l))
                          for l in range(1,32))
                self.assertTrue(0<=added<=y-x)

    def test_strict_neighborhood_and_contact_roots(self):
        for power in range(1,8):
            L=100**power
            p=Q(2,25)
            ep=Q(1,L)
            x=threshold(p)+ep
            self.assertEqual(lower(x,p),0)
            self.assertEqual(lower(x-2*ep,p),(5+p)*ep)


if __name__=='__main__':
    unittest.main()
