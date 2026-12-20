"""Cross-check the one-atom operation without using floating-point rank tests."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import one_selenium as o, critical_mechanics as c, critical_shared as a, diamond_geometry as d


def jac_column(i,g,move):
    _,w,z=a.equilibrium()
    legs=a.line(i,2)
    J=tuple(row for t in (w,z) for row in c.jacobian(legs,t[6*i:6*i+6]))
    power=c.lin(c.hinges(legs),c.torque_about(move,o.offset(g)))
    aug=tuple(r+(-p,) for r,p in zip(J,power+d.Z))
    X,piv,_=c.red(aug)
    assert len(piv)==6
    v=d.transform(i,a.normal())
    return d.dot(v,tuple(r[-1] for r in X[:3]))


def norm2(v):
    return sum(x*x for x in v)


class OneAtom(unittest.TestCase):
    def test_full_jacobian_matches_four_readouts(self):
        got=o.certificate()[0]
        for det,ref in zip(got,(582333,-2831254,-4505449)):
            self.assertLess(abs(det-F(ref,1000)),F(1,1000))
        for i,j in o.SQUARES:
            for (k,g),s,row in zip(o.ends(i,j),o.SIGN,o.ring_matrix(i,j)):
                self.assertEqual(tuple(jac_column(k,g,c.scale(s,o.unit_basis(t,6)))
                                       for t in range(6)),row)
        self.assertGreater(abs(a.certificate()[2]),F(3,100))

    def test_retarget_any_subset_then_restore(self):
        dx0=tuple(F(i,10**15) for i in (7,-2,-1,3,-4,5))
        for i,j in o.SQUARES:
            m=o.updated_moments(i,j,dx0)
            now=tuple(o.height(k,n) for (k,_),n in zip(o.ends(i,j),m))
            for mask in product((False,True),repeat=4):
                goal=tuple(F(k+1,10**14) if flag else before
                           for k,(flag,before) in enumerate(zip(mask,now)))
                dx,step=o.retarget(i,j,m,goal)
                dy,restored=o.retarget(i,j,step,now)
                self.assertEqual(d.add(dx,dy),d.Z+d.Z)
                self.assertEqual(restored,m)
                self.assertLess(max(map(abs,dx)),F(1,10**10))
                self.assertEqual(dx[4:],(0,0))

    def test_squares_never_lose_an_assigned_direction(self):
        owners=set()
        for i in (1,2,3):
            j=(i%3)+1
            base=c.scale(-1,d.OFF[i])
            edges=[(k,d.add(t,base)) for k,t in o.ends(*sorted((i,j)))]
            self.assertEqual(edges.count((i,d.Z)),1)
            owners.add((base,tuple(sorted((i,j)))))
        self.assertEqual(len(owners),3)
        # The four-edge update never alters the second force system.
        self.assertEqual(len(o.SQUARES),3)
        for k in range(4):
            m,r=o.local(k)[5:7]
            self.assertNotEqual(d.dot(d.cross(m,r),o.local(k)[4]),0)

    def test_rational_rotation_preserves_every_bond(self):
        for i in range(4):
            p,q,b=o.local(i)[:3]
            for t in (F(0),F(7,10**6),-F(7,10**6),F(1,31)):
                y=o.swing(i,t)
                self.assertEqual(y==q,not t)
                self.assertEqual(norm2(d.sub(y,p)),norm2(d.sub(q,p)))
                self.assertEqual(norm2(d.sub(y,b)),norm2(d.sub(q,b)))
                self.assertEqual(d.dot(d.sub(y,p),d.sub(y,b)),
                                 d.dot(d.sub(q,p),d.sub(q,b)))
            # Locate an actual rational point inside the small-volume interval.
            z=min((o.swing(i,t) for t in (F(7,10**6),-F(7,10**6))),
                  key=lambda u:abs(d.det([p,u,b])))
            self.assertLess(norm2(d.sub(z,q)),F(8,10**5)**2)
            self.assertLess(abs(d.det([p,z,b])),F(2,10**4))
            self.assertGreater(abs(d.det([p,q,b])),F(4,10**4))
            self.assertNotEqual(norm2(z),norm2(q))

    def test_exact_centres_and_transversality(self):
        for i in range(4):
            p,q,b,v,u,m,r,_=o.local(i)
            centre,r2,h2=o.axis_data(i)
            self.assertEqual(d.cross(d.sub(centre,p),d.sub(b,p)),d.Z)
            self.assertEqual(d.dot(d.sub(q,centre),d.sub(b,p)),0)
            self.assertEqual(norm2(d.cross(d.sub(p,q),d.sub(b,q))),r2*norm2(d.sub(b,p)))
            self.assertEqual(h2*norm2(d.cross(b,p)),d.det([p,q,b])**2)
            self.assertGreater(r2,F(7,2))
            self.assertEqual(d.dot(v,p),0)
            self.assertEqual(d.dot(u,p),1)
            self.assertGreater(abs(d.det([m,r,p])),F(2,1000))

    def test_mother_field_and_threshold(self):
        # Exact marginal in any finite truncation after keeping the tail event.
        for top in (1,2,11,30):
            none=1-F(1,top+2)
            for h in reversed(range(top+1)):
                p=none*F(1,(h+1)**2)
                self.assertEqual(p,F(1,h+1)-F(1,h+2))
                none-=p
                self.assertEqual(none,1-F(1,h+1))
        for n in (1,3,17,101):
            r=F(1,n)
            for h in range(12):
                level=(h+1)//r-1
                self.assertLessEqual(F(1,4**level),4*r**2/F(4**h))
        for x in (F(1,7),F(1,5),F(21,100),F(1,3)):
            p=abs(1-5*x)/(2*x)
            mean=10-4*p if x>=F(1,5) else 10+4*p
            self.assertEqual(2/mean,x)
            self.assertLessEqual(3*(1-p)/mean,F(3,10))

if __name__=='__main__':
    unittest.main()
