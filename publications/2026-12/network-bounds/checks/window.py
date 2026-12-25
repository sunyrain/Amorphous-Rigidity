"""Independent finite check of the two laws of PROOFS.md section 20.

A fixed rational geometry in a single ordinary block. Nothing is extrapolated
from its finite moduli. All adjacent lengths and shear factors are included.
The approximate linear solve only proposes a vector. Bounds use integers.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
import unittest


SIDE=11
VOL=SIDE**3
STEP=(101,105,108)  # integer multiples of 1/100
# Squared diagonal directions share this denominator. Axes are unit directions.
DEN=lcm(*(STEP[i]**2+STEP[j]**2 for i,j in ((0,1),(0,2),(1,2))))
SCALE=10**13
HARD={F(0):F(11,25),F(3,10):F(18,35),F(1):F(8,175)}
SOFT={F(0):F(1,35),F(1,10):F(4,5),F(7,10):F(6,35)}


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mv(rows,v):
    return [sum(a*v[j] for j,a in row.items()) for row in rows]


def assemble(bits, phase):
    """Return D=DEN*A^t A and b=100*DEN*A^t g, without evaluating square roots."""
    # [-5.5,5.5) gives indices -5,...,5. The clamped width 3.2 leaves -2,...,2.
    inside={p:3*i for i,p in enumerate(product(range(-2,3),repeat=3))}
    dim=3*len(inside)
    rows=[{} for _ in range(dim)]
    b=[0]*dim
    # Edges affecting the corrector can only touch positions with indices -3,...,3.
    random_columns=[x for x in range(-3,4) if x%2 == phase]
    assert len(bits)==len(random_columns)
    species=dict(zip(random_columns,bits))
    for p in product(range(-3,4),repeat=3):
        for off in ((1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,-1,0),
                    (1,0,1),(1,0,-1),(0,1,1),(0,1,-1)):
            q=tuple(a+c for a,c in zip(p,off))
            if p not in inside and q not in inside:
                continue
            # Every site has all three axis bonds. xy and yz diagonals need 1-1.
            if off[1] and (off[0] or off[2]):
                if not (species.get(p[0],1) and species.get(q[0],1)):
                    continue
            v=[a*s for a,s in zip(off,STEP)]
            # Axial directions reduced to unit length. Axial g is zero.
            if v.count(0)==2:
                v=list(off)
            sq=dot(v,v)
            factor,rem=divmod(DEN,sq)
            assert not rem
            local={}
            for where,sign in ((p,-1),(q,1)):
                if where in inside:
                    for i,a in enumerate(v):
                        if a:
                            local[inside[where]+i]=sign*a
            for i,vi in local.items():
                b[i]+=factor*vi*v[0]*v[1]
                for j,vj in local.items():
                    rows[i][j]=rows[i].get(j,0)+factor*vi*vj
    return rows,b


def propose(rows,b):
    """Untrusted floating point CG. The proof below tolerates any candidate."""
    a=[{j:v/DEN for j,v in r.items() if v} for r in rows]
    x=[0.]*len(b)
    residual=direction=[v/DEN for v in b]
    rr=dot(residual,residual)
    for _ in range(120):
        if rr<1e-25:
            break
        image=mv(a,direction)
        step=rr/dot(image,direction)
        x=[y+step*d for y,d in zip(x,direction)]
        residual=[r-step*v for r,v in zip(residual,image)]
        new=dot(residual,residual)
        direction=[r+(new/rr)*d for r,d in zip(residual,direction)]
        rr=new
    return [round(y*SCALE) for y in x]


def certificate(rows,b,integer_vector):
    """Return bounds on the non-affine reduction per volume using integers.

    On every complete axis line five interior values have a zero correction at
    the adjacent clamped point. Telescoping from there and Cauchy give
    sum_j u_j^2 <= (1+2+3+4+5) sum_j (u_j-u_{j-1})^2 for that component.
    All three families are present. Thus rows = D >= DEN/15 times the identity.
    """
    x=integer_vector
    assert all(isinstance(a,int) for a in x)
    ax=mv(rows,x)
    residual=[a*SCALE-v for a,v in zip(b,ax)]
    scale=10000*DEN*VOL*SCALE**2
    low=F(2*dot(b,x)*SCALE-dot(x,ax),scale)
    high=low+F(15*dot(residual,residual),scale*DEN)
    return low,high


def probability(law,bits):
    zeros=bits.count(0)
    return sum(w*p**zeros*(1-p)**(len(bits)-zeros) for p,w in law.items())


def audit():
    # Expectation over p, all x-bit patterns and the two x phases. The
    # contribution of outer, clamped-only rows cancels via the common B.
    mx,my,_=STEP
    aff=F(2*10*10*11*(mx*my)**2,10000*(mx**2+my**2)*VOL)*F(4,5)
    results=[]
    for phase in (0,1):
        data=[]
        for bits in product((0,1),repeat=(3+phase)):
            rows,b=assemble(bits,phase)
            lower,upper=certificate(rows,b,propose(rows,b))
            v=b
            moments=[]
            for s in range(1,7):
                moments.append(F(dot(b,v),10000*VOL*DEN**(s+1)))
                if s<6:
                    v=mv(rows,v)
            data.append((bits,(upper,lower,*moments)))
        avgs=[]
        for law in (HARD,SOFT):
            assert sum(probability(law,key) for key,_ in data)==1
            avgs.append([sum(probability(law,key)*vals[i] for key,vals in data)
                        for i in range(8)])
        results.append(avgs)
    out=[]
    for i in (0,1):
        av=[(x+y)/2 for x,y in zip(results[0][i],results[1][i])]
        out.append((aff-av[0],aff-av[1],[aff]+av[2:]))
    return out


class WindowCheck(unittest.TestCase):
    def test_box_and_clamp(self):
        for d in STEP:
            self.assertTrue(5*d<550<6*d)
            self.assertTrue(2*d<550-320<3*d)

    def test_distance_table_against_stencil(self):
        # Compare Hessian and affine force to a separate construction from the
        # six distance bands, including the clamp by physical coordinates.
        from certificates import allowed
        for phase,bits in [(0,(1,0,0)), (1,(1,0,1,1)), (1,(0,0,0,0))]:
            rng=range(-5,6)
            coords={p:tuple(k*d for k,d in zip(p,STEP)) for p in product(rng,repeat=3)}
            free=[p for p,x in coords.items() if max(map(abs,x))<550-320]
            idx={p:3*i for i,p in enumerate(free)}
            labels=dict(zip([j for j in range(-3,4) if j%2==phase],bits))
            dim=len(idx)*3
            direct=[{} for i in range(dim)]
            force=[0]*dim
            for p in free:
                for off in product((-1,0,1),repeat=3):
                    if not any(off):
                        continue
                    q=tuple(a+b for a,b in zip(p,off))
                    d=[a-b for a,b in zip(coords[p],coords[q])]
                    norm2=dot(d,d)
                    if not allowed(F(norm2,10000),labels.get(p[0],1),labels.get(q[0],1)):
                        continue
                    for i in range(3):
                        if not d[i]:
                            continue
                        row=idx[p]+i
                        force[row]+=F(DEN*d[i]*d[0]*d[1],norm2)
                        for j in range(3):
                            if not d[j]:
                                continue
                            a=F(DEN*d[i]*d[j],norm2)
                            k=idx[p]+j
                            direct[row][k]=direct[row].get(k,0)+a
                            if q in idx:
                                k=idx[q]+j
                                direct[row][k]=direct[row].get(k,0)-a
            rows,b=assemble(bits,phase)
            self.assertEqual(direct,rows)
            self.assertEqual(force,b)

    def test_elastic_response(self):
        (a,b,m),(c,d,n)=audit()
        self.assertTrue(0<c<=d<a<=b)
        self.assertLess(b-a,F(1,10**20))
        self.assertLess(d-c,F(1,10**20))
        self.assertEqual(m[:5],n[:5])
        self.assertNotEqual(m[5],n[5])
        nums=[(69397224961852,69397224961853),
              (69397136798172,69397136798173),
              (88163679,88163680)]
        for (x,y),(u,v) in zip(((a,b),(c,d),(a-d,b-c)),nums):
            self.assertTrue(F(u,10**14)<x<=y<F(v,10**14))


if __name__ == '__main__':
    (a,b,m),(c,d,n)=audit()
    print('P',format(float(a),'.16g'),format(float(b-a),'.3g'))
    print('Q',format(float(c),'.16g'),format(float(d-c),'.3g'))
    print('Difference',format(float(a-d),'.16g'),format(float(b-c),'.16g'))
    print('First moments, P minus Q', [float(x-y) for x,y in zip(m,n)])
    print('Rational enclosures, lower and upper (denominator 10^14)')
    print([(x*10**14//1,-((-y*10**14)//1)) for x,y in [(a,b),(c,d),(a-d,b-c)]])
