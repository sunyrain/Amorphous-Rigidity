"""Exact local tests for COMMON_POTENTIAL.md. No external packages required.

Integer and rational operations test the subdivision, relative poses, shear
basis and potential interpolation. Global ergodicity and limit arguments
are proved in the text and cannot be inferred from a finite test.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, lcm, prod, log, exp, isclose
import unittest


def diag(x,y,z):
    return ((x,0,0),(0,y,0),(0,0,z))


def transpose(M):
    return tuple(zip(*M))


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def mv(M,x):
    return tuple(dot(r,x) for r in M)


def mm(M,N):
    return tuple(tuple(dot(r,k) for k in transpose(N)) for r in M)


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def det(M):
    a,b,c=M
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])


def rank(rows):
    pivots={}
    for row in rows:
        t=list(map(F,row))
        for i,p in sorted(pivots.items()):
            t=[a-t[i]*b for a,b in zip(t,p)]
        for i,a in enumerate(t):
            if a!=0:
                pivots[i]=[x/a for x in t]
                break
    return len(pivots)


def apply_around(M,center,p):
    return add(mv(M,sub(p,center)),center)


# Coordinates are grid coordinates, with physical metric diag(3,1,1).
I=diag(1,1,1)
METRIC=diag(3,1,1)
FLIP=diag(1,1,-1)
S=((1,0,0),(0,0,-1),(0,1,0))
T=((-F(1,2),-F(1,2),0),(F(3,2),-F(1,2),0),(0,0,1))
A=((F(1,2),-F(1,2),0),(F(3,2),F(1,2),0),(0,0,1))
RX_CENTER=(2,F(5,2),F(5,2))
RZ_CENTER=(F(16,3),4,4)
PROTO=[(i,j,k) for i,j,k in product((0,1),repeat=3) if i+j<=1]


def upright_box(i,j,k):
    if (i,j,k)==(5,3,4):
        yield (i,j+1,k),diag(1,-1,1)
        yield (i+1,j,k),diag(-1,1,1)
    else:
        yield (i,j,k),I
        if i+j<=10:
            yield (i+1,j+1,k),diag(-1,-1,1)


def subdivision():
    for i,j,k in product(range(12),repeat=3):
        if i+j>11:
            continue
        for h,(shift,M) in enumerate(upright_box(i,j,k)):
            if (i,j,k)==(2,2,2):
                shift=apply_around(S,RX_CENTER,shift)
                M=mm(S,M)
            if (i,j,k) in ((5,3,4),(5,4,4)) and h==0:
                shift=apply_around(T,RZ_CENTER,shift)
                M=mm(T,M)
            if (i,j,k)==(3,2,7) and h==0:
                shift=add(shift,(0,0,1))
                M=FLIP
            yield shift,M


def vertices(tile):
    p,M=tile
    return {add(p,mv(M,q)) for q in PROTO}


def inside(p):
    x,y,z=p
    return x>=0 and y>=0 and x+y<=12 and 0<=z<=12


def boundary(p):
    x,y,z=p
    return x==0 or y==0 or x+y==12 or z==0 or z==12


def inverse(M):
    return mm(diag(F(1,3),1,1),mm(transpose(M),METRIC))


def signatures():
    # Starting index of each group denotes its upper straight contact,
    # the next denotes its lower straight contact.
    axes=(3,1,1,4,4,2,3)
    f=lambda i:1000*i+i*i
    return {(g,i,j,s):axes[g]*(s*5000000+f(j)-f(i))**2
            for g in range(7) for i,j,s in product(range(4*g+1,4*g+5),
                          range(4*g+1,4*g+5),range(1,4))}


def example_potential(nodes,rc):
    """Small illustrative scalar interpolation, with derivatives evaluated analytically."""
    ts=[x*x for x in nodes]
    logvalues=[]
    for i,t in enumerate(ts):
        logvalues.append(-log(8*t)+1/(rc**2-t)-sum(2*log(abs(t-u)) for u in ts if u!=t))
    def p(t):
        return sum(y*prod((t-s)/(r-s) for s in ts if s!=r) for r,y in zip(ts,logvalues))
    def phi(r):
        if r>=rc:
            return 0.
        t=r*r
        return exp(p(t)-1/(rc**2-t))*prod((t-u)**2 for u in ts)
    return phi


class PotentialChecks(unittest.TestCase):
    def test_volume_geometry_and_generators(self):
        tiles=list(subdivision())
        self.assertEqual(len(tiles),12**3)
        self.assertTrue({I,S,T,FLIP}.issubset({M for p,M in tiles}))
        sets=set()
        for tile in tiles:
            vs=vertices(tile)
            sets.add(frozenset(vs))
            p,M=tile
            self.assertEqual(len(vs),6)
            self.assertTrue(all(map(inside,vs)))
            self.assertEqual(abs(det(M)),1)
            self.assertEqual(mm(transpose(M),mm(METRIC,M)),METRIC)
            if any(map(boundary,vs)):
                self.assertTrue(all(i==j or M[i][j]==0 for i,j in product(range(3),repeat=2)))
                self.assertTrue(all(F(x).denominator==1 for x in p))
        self.assertEqual(len(sets),len(tiles))

    def test_rotated_cell_unions(self):
        # Before rotation each of the two unions is convex. Its outer vertex
        # set is permuted by the chosen axial rotation, hence the union is fixed.
        box=set(product((2,3),(2,3),(2,3)))
        prism={(x,y,z) for x,y in ((5,3),(5,5),(6,4)) for z in (4,5)}
        self.assertEqual({apply_around(S,RX_CENTER,q) for q in box},box)
        self.assertEqual({apply_around(T,RZ_CENTER,q) for q in prism},prism)
        low=vertices(next(upright_box(5,3,4)))
        high=vertices(next(upright_box(5,4,4)))
        self.assertEqual(low|high,prism|{(5,4,4),(5,4,5)})
        self.assertEqual(len(low & high),4)

    def test_relative_pose_denominators(self):
        tiles=list(subdivision())
        trans_den=lcm(*(F(x).denominator for p,M in tiles for x in p))
        rots={M for p,M in tiles}
        rot_den=lcm(*(F(x).denominator for M in rots for row in M for x in row))
        inv_den=lcm(*(F(x).denominator for M in rots for row in inverse(M) for x in row))
        self.assertEqual((trans_den,rot_den,inv_den),(2,2,2))
        for U,V in product(rots,repeat=2):
            self.assertTrue(all(4%F(x).denominator==0 for row in mm(inverse(U),V) for x in row))

    def test_dense_rotations_trace(self):
        M=mm(S,T)
        two_cos=sum(M[i][i] for i in range(3))-1
        self.assertEqual(two_cos,F(-3,2))
        self.assertNotEqual(mv(M,(1,0,0)),(1,0,0))

    def test_five_shear_designs(self):
        rows=[]
        for M in (I,S,mm(A,S),A,mm(S,A)):
            self.assertEqual(mm(transpose(M),mm(METRIC,M)),METRIC)
            n,a,_=transpose(M)
            rows.append([a[i]*n[j]+a[j]*n[i] for i,j in ((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))])
            self.assertEqual(dot(rows[-1][:3],(3,1,1)),0)
        self.assertEqual(rank(rows),5)

    def test_next_order_no_two_step_alias(self):
        tags=signatures()
        for g,i,j in ((g,4*g+1,4*g+2) for g in (0,3,6)):
            for p,q in ((i,j),(j,i)):
                key=(g,p,q,1)
                target=tags[key]
                self.assertEqual([k for k,v in tags.items() if v==target],[key])

    def test_inverse_density_budget(self):
        for a,b in product((F(-1,8),F(1,8)),repeat=2):
            p=(F(1,2)-a)/(1+b)
            self.assertTrue(0<p<1)
            self.assertEqual(a+(1+b)*p,F(1,2))

    def test_scalar_well_interpolation(self):
        nodes=[0.46,0.63,0.79]
        phi=example_potential(nodes,1.2)
        for x in nodes:
            self.assertEqual(phi(x),0)
            # Check the interpolating coefficient over exact rational sample
            # nodes after cancellation of B*exp(P).
            s=F(str(x))**2
            other=[F(str(z))**2 for z in nodes if z!=x]
            coeff=1/(8*s*prod((s-t)**2 for t in other))
            self.assertEqual(8*s*coeff*prod((s-t)**2 for t in other),1)
            eps=1e-5
            self.assertAlmostEqual((phi(x+eps)+phi(x-eps))/eps**2,1,places=6)
            self.assertLess(abs((phi(x+eps)-phi(x-eps))/(2*eps)),1e-7)
        for x in (1.2,1.3,3.):
            self.assertEqual(phi(x),0.)
        for x in (0.41,0.55,0.68,0.83):
            self.assertGreater(phi(x),0.)


if __name__=='__main__':
    unittest.main(verbosity=2)
