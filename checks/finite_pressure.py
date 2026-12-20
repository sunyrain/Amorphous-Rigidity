"""Finite boundary, exact angle work, and sphere-averaged traction checks."""
from fractions import Fraction as Q
import itertools as it
import unittest
try:
    from .chain_observables import dot
    from .mismatch import sample
    from .selenium import diff
    from .chain_energy import mv,add,mul,trans
    from .acoustic import proj,I
except ImportError:
    from chain_observables import dot
    from mismatch import sample
    from selenium import diff
    from chain_energy import mv,add,mul,trans
    from acoustic import proj,I


def u(p):
    x,y,z = p
    return (x*x*y+2*z,y*z*z+x*x,x*y*z+z*z)


def du(p):
    x,y,z = p
    return [(2*x*y, x*x, 2),(2*x,z*z,2*z*y),(y*z,x*z,x*y+2*z)]


def line(p,q):
    d = diff(q,p)
    vals = [dot(d,mv(du(t),d)) for t in (p,mul(Q(1,2),add(p,q)),q)]
    return Q(vals[0]+4*vals[1]+vals[2],6)


def sphere_average_polynomial(column,degree):
    # The only angular factor used here is n_1^degree.
    return Q(column,degree+1) if degree%2==0 else 0


class FinitePressure(unittest.TestCase):
    def test_compatible_nonuniform_angle(self):
        ps,D,nb,_,_ = sample((1,2,2,3))
        v = sum([u(p) for p in ps],())
        g = mv(D,v)
        for i,j in it.permutations(range(len(ps)),2):
            self.assertEqual(line(ps[i],ps[j]),dot(diff(ps[i],ps[j]),diff(u(ps[i]),u(ps[j]))))
        # The first six angles of a 4-coordinated Ge, in the same local
        # weighting as mismatch.rows_at, use |a||b| times D cos(theta).
        cnt = 0
        for j,k in it.combinations((2,3,5,7),2):
            p,q,r = ps[0],ps[j],ps[k]
            a,b = diff(q,p),diff(r,p)
            s,t = dot(a,a),dot(b,b)
            value = (1-Q(dot(a,b),s))*line(p,q)+(1-Q(dot(a,b),t))*line(p,r)-line(q,r)
            self.assertEqual(value,g[nb+cnt])
            cnt += 1

    def test_sphere_divergence_on_anisotropic_stress(self):
        # psi=x_1^k, S=Delta psi I-Hessian psi has S_22=S_33.
        for k in range(2,14):
            for r in [Q(1,5),Q(1),Q(7,2)]:
                c = k*(k-1)*r**(k-2)
                p = 2*c*sphere_average_polynomial(1,k-2)
                b = p*Q(3,k+1)
                nn = c*(sphere_average_polynomial(1,k-2)-sphere_average_polynomial(1,k))
                self.assertEqual(3*(nn-p/3),b-p)
        # A nonzero divergent stress S=x tensor x needs the correction.
        for r in [1,2,3]:
            p = r*r
            vol = Q(3*p,5)
            missing = 4*vol  # div(x tensor x)=4 x in 3D.
            self.assertEqual(3*p-p,vol-p+missing)

    def test_convolution_and_infinite_distance(self):
        # Overlap of unit balls divided by volume is
        # 1-3t/4+t^3/16 on [0,2].
        area = Q(8,3)-Q(3,4)*4+Q(64,16*6)
        self.assertEqual(3*area,1)
        for d in (3,4,7):
            ratio = area/d**3
            self.assertEqual(ratio,Q(1,3*d**3))

    def test_periodic_translation_sum(self):
        # A finite arbitrary projection: average over all origin shifts
        # twice, observing the fixed cell contribution exactly.
        n = 11
        P = [(1,2,4,3,-1,0,-1,3,8,6,2), tuple(range(n))]
        width = 3
        g = [2*i+1 for i in range(n)]
        def source(i):
            return [s*int((j-i)%n < width) for j,s in enumerate(g)]
        sums = [proj(P,source(i)) for i in range(n)]
        avg = sum(dot(z,source(j)) for z in sums for j in range(n))/(n*width**2)
        self.assertEqual(avg,dot(g,proj(P,g))/n)


if __name__ == '__main__':
    unittest.main()
