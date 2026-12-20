"""Independent exact cross-checks for Theorem 82.

The Bloch determinant uses the three bars joining the two rigid stars.
The six-coordinate derivative uses unit differences of moment equations.
The deformed-cell traction check includes non-planar faces.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import sys
from pathlib import Path
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import critical_mechanics as c, diamond_geometry as d, critical_bridge as br
from research import critical_shared as shared, one_selenium as osel, critical_cost as cost

O=(0,0,0)
U=((1,0,0),(0,1,0),(0,0,1))
L=((0,530000000,530000000),(530000000,0,530000000),(530000000,530000000,0))
L=tuple(tuple(F(x,10**8) for x in row) for row in L)
B=(F(265,100),)*3


def mul(a,x):
    return tuple(a*t for t in x)


def add(*xs):
    return tuple(map(sum,zip(*xs)))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def cross(x,y):
    return tuple(x[(j+1)%3]*y[(j+2)%3]-x[(j+2)%3]*y[(j+1)%3] for j in range(3))


def mv(rows,x):
    return tuple(dot(r,x) for r in rows)


def det(A):
    """Fraction-free Bareiss for integer matrices, or exact fractions."""
    a=[list(r) for r in A]
    n=len(a)
    sign=1
    den=1
    for j in range(n-1):
        h=next((k for k in range(j,n) if a[k][j]),None)
        if h is None:
            return 0
        if h!=j:
            a[h],a[j]=a[j],a[h]
            sign=-sign
        p=a[j][j]
        for k in range(j+1,n):
            for l in range(j+1,n):
                num=p*a[k][l]-a[k][j]*a[j][l]
                if isinstance(num,int) and isinstance(den,int):
                    value,r=divmod(num,den)
                    assert r==0
                else:
                    value=F(num,den)
                a[k][l]=value
        den=p
    return sign*a[-1][-1]


def rods(i,integer=False):
    a,p,q,b=d.path('all',i,2)
    if not integer:
        a,p,q,b=(mul(F(1,d.S),t) for t in (a,p,q,b))
    return [(sub(y,x),cross(x,sub(y,x)),cross(sub(y,b),sub(y,x)))
            for x,y in ((a,q),(p,q),(p,b))]


def bloch_det():
    a=[]
    for i,z in enumerate((1,2,3,4)):
        for f,u,v in rods(i,True):
            a.append(mul(-1,f+u)+mul(z,f+v))
    return det(a)


def wrench_residual(p,q,b,w):
    a=O
    f,m=w[:3],w[3:]
    return tuple(dot(sub(m,cross(x,f)),sub(y,x)) for x,y in ((a,p),(p,q),(q,b)))


def unit_difference(i,loads,line=None):
    _,p,q,b=line if line else (mul(F(1,d.S),x) for x in d.path('all',i,2))
    def value(x):
        return sum((wrench_residual(x[:3],x[3:],b,w[6*i:6*i+6]) for w in loads),())
    x=p+q
    y=value(x)
    assert not any(y)
    columns=[sub(value(tuple(v+int(k==j) for k,v in enumerate(x))),y) for j in range(6)]
    return det(columns)


def periodic_shift(n,tag):
    i,j,k=(v%3 for v in n)
    return tuple(F(((i+3*j+5*k+tag+h)**2+5*h*j*j+3*i*k)%17-8,10**5)
                 for h in (1,3,5))


@lru_cache(maxsize=None)
def corner(n):
    return add(mv(L,sub(n,(F(1,2),)*3)),periodic_shift(n,1))


def face_pairings(w,S):
    @lru_cache(maxsize=None)
    def face(n,j):
        u=U[(j+2)%3]
        v=U[(j+1)%3]
        a,b,p,q=(corner(t) for t in (n,add(n,u),add(n,u,v),add(n,v)))
        f=m=O
        for y,z in ((b,p),(p,q)):
            area=mul(F(1,2),cross(sub(y,a),sub(z,a)))
            load=mul(F(1,det(L)),mv(S,area))
            f=add(f,load)
            m=add(m,cross(mul(F(1,3),add(a,y,z)),load))
        k=6*(j+1)
        offset=add(w[k+3:k+6],mul(F(1,2),cross(L[j],w[k:k+3])))
        return f+add(m,offset)

    total=[[0]*3 for _ in U]
    for n in product(range(3),repeat=3):
        out=[face(n,j) for j in range(3)]
        inside=mul(-1,add(*out))
        incoming=[face(add(n,U[j]),j) for j in range(3)]
        assert not any(add(inside,*incoming))
        an=add(mv(L,n),periodic_shift(n,3))
        for off,pair in zip((O,)+U,[inside]+out):
            h=sub(n,off)
            bn=add(mv(L,h),B,periodic_shift(h,7))
            D=sub(bn,an)
            for j,k in product(range(3),repeat=2):
                total[j][k]+=pair[j]*D[k]
    return tuple(mul(F(1,27),r) for r in total)


class CriticalReview(unittest.TestCase):
    def test_bloch_direct_bars(self):
        self.assertEqual(bloch_det()%1_000_000_007,964952497)
        for i in range(4):
            self.assertEqual(abs(det([r[0] for r in rods(i,True)])),
                             11938873888075491970000000)

    def test_atomic_realization(self):
        loads,stresses,_,_,_=c.certificate()
        tensors=[]
        for w in loads:
            tensor=[[0]*3 for j in U]
            Ta=Tb=Fnet=O
            for i in range(4):
                r=rods(i)
                f,m=w[6*i:6*i+3],w[6*i+3:6*i+6]
                vectors=[t[0] for t in r]
                coeffs=[F(det(vectors[:j]+[f]+vectors[j+1:]),det(vectors)) for j in range(3)]
                result=[add(*(mul(s,t[j]) for s,t in zip(coeffs,r))) for j in range(3)]
                self.assertEqual(result[:2],[f,m])
                Fnet=add(Fnet,f)
                Ta=add(Ta,result[1])
                Tb=add(Tb,result[2])
                b=B if i==0 else sub(B,L[i-1])
                for j,k in product(range(3),repeat=2):
                    tensor[j][k]+=f[j]*b[k]
            self.assertEqual((Fnet,Ta,Tb),(O,O,O))
            tensors.append(tuple(map(tuple,tensor)))
        self.assertEqual(tuple(tensors),stresses)
        response=[(a[0][0]-a[1][1],a[0][1]) for a in tensors]
        self.assertGreater(abs(det(response)),3)

    def test_jacobian_without_symbolic_derivatives(self):
        loads,_,_,js,_=c.certificate()
        actual=tuple(unit_difference(i,loads) for i in range(4))
        self.assertEqual(actual,js)
        self.assertGreater(min(map(abs,actual)),F(1,1000))

    def test_exact_flux_on_bent_cells(self):
        loads,stresses,_,_,_=c.certificate()
        for w,S in zip(loads,stresses):
            self.assertEqual(face_pairings(w,S),S)


    def test_planar_closure(self):
        n,groups=c.plane_data()
        for g in groups:
            self.assertGreater(abs(det(g)),F(1,10**13))
        for normals in product(*groups):
            d0=det(normals)
            self.assertGreater(abs(d0),F(17,10))
            originals=[sub(B,x) for x in L]
            rhs=[-dot(v,x) for v,x in zip(normals,originals)]
            change=tuple(F(det([r[:j]+(b,)+r[j+1:] for r,b in zip(normals,rhs)]),d0)
                         for j in range(3))
            self.assertLess(max(map(abs,change)),F(6,10**6))
            for i,(v,t) in enumerate(zip(normals,originals),1):
                b=add(t,change)
                self.assertEqual(dot(v,b),0)
                p,q=[mul(F(1,d.S),d.transform(i,k)) for k in c.CSEED[1:3]]
                projected=[sub(x,mul(F(dot(v,x),dot(v,v)),v)) for x in (p,q)]
                for x,y in zip((p,q),projected):
                    self.assertLess(max(map(abs,sub(x,y))),F(5,10**6))
                p,q=projected
                for chord in (q,sub(q,p),sub(b,p)):
                    self.assertEqual(dot(v,chord),0)
                H=[cross(x,y)+sub(y,x) for x,y in ((O,p),(p,q),(q,b))]
                self.assertGreater(det([[dot(x,y) for x in H] for y in H]),0)


    def test_bridge_both_lengths(self):
        loads,S,response,one,two,gram=br.certificate()
        self.assertGreater(response,15)
        self.assertEqual(face_pairings(loads[0],S[0]),S[0])
        self.assertEqual(tuple(abs(unit_difference(i,loads)) for i in range(4)),two)
        for i in range(4):
            a,p,b=br.chain(i,1)
            f,m=loads[0][6*i:6*i+3],loads[0][6*i+3:6*i+6]
            def work(q):
                t=sub(m,cross(q,f))
                return dot(m,q),dot(t,sub(b,q))
            self.assertEqual(work(p),(0,0))
            cols=[work(add(p,t)) for j,t in enumerate(U) if j!=br.FREE[i]]
            self.assertEqual(abs(det(cols)),one[i])
        self.assertEqual(sum(S[0][j][j] for j in range(3)),0)

    def test_mixed_extreme_nodes(self):
        # Directly check the moments in global and relative coordinates.
        # No nullspace basis or force parameterization is needed.
        for side,l,k in product((0,1),(1,2),(1,2)):
            axes=[]
            for i,n in zip((0,1) if side==0 else (2,3),(l,k)):
                q=br.chain(i,n)
                root=q[0] if side==0 else q[-1]
                self.assertGreater((1-2*side)*q[-1][0],2)
                for x,y in zip(q,q[1:]):
                    v=sub(y,x)
                    axes.append(cross(sub(x,root),v)+v)
            self.assertEqual(tuple(axes),br.pair_axes(side,l,k))
            G=[[dot(x,y)-F(i==j,16) for i,x in enumerate(axes)]
               for j,y in enumerate(axes)]
            for h in range(1,len(axes)+1):
                self.assertGreater(det([row[:h] for row in G[:h]]),0)


    def test_shared_common_ge(self):
        S,T,z,j1,j2,g=shared.certificate()
        x,w,u=shared.equilibrium()
        for i in range(4):
            self.assertEqual(abs(unit_difference(i,(w,u),shared.line(i,2))),j2[i])
            _,p,q,b=shared.line(i,2)
            _,p0,q0,b0=shared.position(i,2)
            self.assertEqual((p,b),(p0,b0))
            self.assertEqual(abs(det([p,q,b])),F(20130391067193,5*10**16))
            self.assertEqual(abs(det([p,q0,b])),F(184870307,5*10**16))
        for stress,wrench in ((S,w),(T,u)):
            self.assertEqual(face_pairings(wrench,stress),stress)
        self.assertEqual(tuple(det([[dot(x,y) for x in m] for y in m])
                               for m in (shared.axes(*t) for t in
                                         product((0,1),(1,2),(1,2)))),g)
        self.assertGreater(min(g),F(3,10**6))
        self.assertEqual(det([(m[0][0]-m[1][1],m[0][1]) for m in (S,T)]),z)

    def test_shared_mark_law(self):
        # Rational probabilities on every finite level censoring. The
        # independent event of no higher mark has probability 1-rho_{k+1}.
        for k in range(1,21):
            absent=1-F(1,k+2)
            for h in range(k,-1,-1):
                beta=F(1,(h+1)**2)
                self.assertEqual(absent*beta,F(1,h+1)-F(1,h+2))
                absent*=1-beta
            self.assertEqual(absent,0)
        for r in (F(1),F(1,2),F(4,7),F(1,20)):
            for h in range(11):
                v=r/(h+1)
                m=int(1/v)-1
                self.assertGreaterEqual(m,h)
                self.assertLessEqual(F(1,4**m),F(5,4**h)*r**2)
                # The same success rate gives the dyadic window ages.
                q=v/3
                self.assertEqual((2-q)/q,6*(h+1)/r-1)
        for p in (F(0),F(3,8),F(1)):
            for n in (1,2,3):
                r=F(1,5)
                missing=F(0)
                from math import comb
                for k in range(3*n+1):
                    missing+=comb(3*n,k)*r**k*(1-r)**(3*n-k)*p**(n*n*k)
                self.assertEqual(1-missing,1-(1-r*(1-p**(n*n)))**(3*n))


    def test_one_se_full_chain_ring_differentiation(self):
        # Independently differentiate all six implicit equations for p,q.
        # No use of the homogeneous expression for the controlled height.
        _,w,z=shared.equilibrium()
        def derivative(i,t):
            _,p,q,b=shared.line(i,2)
            def residual(u):
                return sum((wrench_residual(u[:3],u[3:],b,x[6*i:6*i+6])
                            for x in (w,z)),())
            zero=residual(p+q)
            self.assertFalse(any(zero))
            columns=[residual(tuple(x+int(j==s) for s,x in enumerate(p+q)))
                     for j in range(6)]
            denom=det(columns)
            self.assertNotEqual(denom,0)
            result=[]
            for e in range(6):
                dx=tuple(int(s==e) for s in range(6))
                moment=sub(dx[3:],cross(mv(L,t),dx[:3]))
                rhs=mul(-1,wrench_residual(p,q,b,dx[:3]+moment))+O
                dp=tuple(F(det(columns[:j]+[rhs]+columns[j+1:]),denom)
                         for j in range(3))
                result.append(dot(dp,d.transform(i,shared.normal())))
            return tuple(result)
        for i,j in [(1,2),(1,3),(2,3)]:
            r,s=U[i-1],U[j-1]
            k=add(r,s)
            # Counterclockwise in index coordinates, +i,+j,-i,-j.
            rows=(mul(-1,derivative(i,r)),derivative(i,k),
                  derivative(j,s),mul(-1,derivative(j,k)))
            self.assertEqual(rows,osel.ring_matrix(i,j))
            self.assertGreater(abs(det([r[:4] for r in rows])),580)

    def test_one_se_rigid_axis(self):
        for i in range(4):
            _,p,q,b=shared.line(i,2)
            u=sub(b,p)
            radius2=F(dot(cross(u,sub(q,p)),cross(u,sub(q,p))),dot(u,u))
            height2=F(det([p,q,b])**2,dot(cross(p,b),cross(p,b)))
            self.assertGreater(radius2,F(35,10))
            self.assertGreater(height2,F(69,10**6)**2)
            self.assertLess(height2,F(70,10**6)**2)
            # Squared chord equals 2 D^2 / (1+sqrt(1-D^2/radius^2)).
            self.assertLess(2*height2,F(71,10**6)**2*(2-height2/radius2))
            for t in (F(1,10**5),F(-1,10**5)):
                y=osel.swing(i,t)
                for a in (b,p):
                    self.assertEqual(dot(sub(y,a),sub(y,a)),dot(sub(q,a),sub(q,a)))


    def test_atomic_complementary_work(self):
        # Assemble the full atom-level work, using chord derivatives.
        # Each periodic mask can have arbitrary microscopic velocity noise.
        _,w,_=shared.equilibrium()
        b,bound,scalars,joint_costs,joint=cost.certificate()
        S=c.stresses(w)
        A=((3,2,-1),(0,-2,1),(1,0,-1))
        exact=sum(dot(u,v) for u,v in zip(S,A))
        totals=[[] for _ in range(5)]
        def angle_work(t,x,y,u,v):
            a=dot(x,u)/dot(x,x)
            b=dot(y,v)/dot(y,y)
            return t*(dot(x,v)+dot(y,u)-dot(x,y)*(a+b))
        for mask in product((1,2),repeat=4):
            acc=F(0)
            C=F(0)
            ends=[[],[]]
            for i,l in enumerate(mask):
                r=shared.line(i,l)
                f,m=w[6*i:6*i+3],w[6*i+3:6*i+6]
                noise=[(1,4,-2)]+[(k,3*i-2,k*i+2) for k in range(l)]+[(2,-3,5)]
                vel=[add(mv(A,x),h) for x,h in zip(r,noise)]
                delta=[sub(y,x) for x,y in zip(r,r[1:])]
                dv=[sub(y,x) for x,y in zip(vel,vel[1:])]
                ends[0].append((delta[0],dv[0]))
                ends[1].append((mul(-1,delta[-1]),mul(-1,dv[-1])))
                for x,u in zip(delta,dv):
                    acc+=dot(f,x)*F(dot(x,u),dot(x,x))
                    C+=dot(f,x)**2
                for k in range(l):
                    x,y=mul(-1,delta[k]),delta[k+1]
                    u,v=mul(-1,dv[k]),dv[k+1]
                    y0=cross(x,y)
                    t=F(dot(sub(cross(r[k+1],f),m),y0),dot(y0,y0))
                    acc+=angle_work(t,x,y,u,v)
                    C+=t*t*dot(x,x)*dot(y,y)
            for side in (0,1):
                angles,_=cost.star_certificate(w,side,mask)
                for t,(i,j) in zip(angles,cost.PAIRS):
                    x,u=ends[side][i]
                    y,v=ends[side][j]
                    acc+=angle_work(t,x,y,u,v)
                    C+=t*t*dot(x,x)*dot(y,y)
            self.assertEqual(acc,exact)
            totals[mask.count(1)].append(C)
        self.assertEqual(tuple(sum(row)/len(row) for row in totals),b)
        self.assertLess(bound,210)
        self.assertGreater(scalars[0],F(225,10**5))
        self.assertGreater(scalars[1],F(63,10**5))
        self.assertGreater(joint,F(26,10**12))


if __name__=='__main__':
    unittest.main()
