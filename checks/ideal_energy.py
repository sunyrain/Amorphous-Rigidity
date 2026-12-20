"""Small exact-arithmetic consequences of the real coordinate enclosures.

Run research/ideal_energy.py for the enclosing matrix and rank proofs.
No numerical dependencies are used by this test file.
"""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import ideal_exchange as ie

if not __debug__:
    raise SystemExit("Run without -O.")
ARCHIVE=json.loads((ie.v.DATA/"ideal_energy.json").read_text())
S=ARCHIVE["scale"]
T=ARCHIVE["contact_scale"]
DATA=ARCHIVE["data"]
U="pair"
V="pair_wide"
ZERO="pair0"
FULL="pair6"
BASIS=[[int(i==j) for j in range(6)] for i in range(6)]
BULK=[1,1,1,0,0,0]


def inertia_det(A):
    """Bareiss elimination on a symmetric integer matrix with nonzero
    leading principal minors. Also count positive pivots by congruence."""
    d=1
    n=0
    a=[list(row) for row in A]
    for k in range(len(a)):
        row=a[k]
        p=row[k]
        assert p!=0
        n+=int(p*d>0)
        for i in range(k+1,len(a)):
            w=a[i]
            for j in range(i,len(a)):
                w[j]=(w[j]*p-row[i]*row[j])//d
        d=p
    return n,d


def shift(A,x):
    return [[a+(x if i==j else 0) for j,a in enumerate(row)] for i,row in enumerate(A)]


def combine(A,B,a,b):
    return [[a*x+b*y for x,y in zip(u,v)] for u,v in zip(A,B)]


def form(A,e):
    return sum(x*y*a for x,row in zip(e,A) for y,a in zip(e,row))


def minor(A,use):
    return [[A[i][j] for j in use] for i in use]


def spectrum(item,x,sign):
    return inertia_det(combine(shift(item["C"],sign*6*item["radius"]),
                               shift(item["affine"],-sign*6),x.denominator,-x.numerator))[0]


def shear_free(C,j):
    use=[k for k in range(6) if k!=j]
    return F(inertia_det(C)[1],inertia_det(minor(C,use))[1])


def joint(f,k,sign=0):
    z=DATA[f][k]["joint"]
    return shift(z["C"],sign*len(z["C"])*z["radius"])


def pencil(f):
    """The determinant of this symmetric pencil detects all changes of
    the inertia of C_pair0 - C_pair6, including non-coordinate loads."""
    G,H=joint(f,ZERO),joint(f,FULL)
    n=len(G)-6
    C=[[0]*(6+2*n) for _ in range(6+2*n)]
    for A,ids,sign in ((G,list(range(6+n)),1),
                       (H,[*range(6),*range(6+n,6+2*n)],-1)):
        for i,r in zip(ids,A):
            for j,x in zip(ids,r):
                C[i][j]+=sign*x
    return C,n


def coefficients(f):
    """Prove all coefficient signs and absence of a pole-side root."""
    C,n=pencil(f)
    m=len(C)
    # Uniform principal-submatrix spectral gap > 1e-13 in real units.
    gap=10**9
    assert T==10**22
    r=max(DATA[f][k]["joint"]["radius"] for k in (ZERO,FULL))
    d=2*m*r
    assert 10000*((gap+d)**m-gap**m)<gap**m
    lower=[];upper=[]
    for j in range(2*n+1):
        mid=err=0
        for omitted in combinations(range(6,m),j):
            keep=[i for i in range(m) if i not in omitted]
            A=minor(C,keep)
            plus=inertia_det(shift(A,gap))[0]
            minus=inertia_det(shift(A,-gap))[0]
            assert plus==minus
            value=inertia_det(A)[1]*(-1)**sum(i>=6+n for i in omitted)
            mid+=value
            err+=abs(value)
        # Store 10,000 times the interval to avoid rational arithmetic.
        lower.append((10000*mid-err)*T**j)
        upper.append((10000*mid+err)*T**j)
    cutoff=2 if f==U else 4
    assert all(v>0 for v in lower[:cutoff])
    assert all(v<0 for v in upper[cutoff:])
    assert -upper[-1]>sum(max(abs(l),abs(u)) for l,u in zip(lower[:-1],upper[:-1]))
    return lower,upper


def at_root(f,lam):
    C,n=pencil(f)
    z=lam/(1-lam)
    a,b=z.numerator,z.denominator
    M=[[x*b for x in r] for r in C]
    for i in range(6,len(M)):
        M[i][i]+=T*a*(1 if i<6+n else -1)
    r=max(DATA[f][k]["joint"]["radius"] for k in (ZERO,FULL))
    h=2*len(C)*b*r
    lo,_=inertia_det(shift(M,-h))
    hi,_=inertia_det(shift(M,h))
    assert lo==hi
    return hi-n


def Q(f,k,lam,e,sign):
    """An outer bound in the original energy units. None denotes +infinity."""
    A=joint(f,k,sign)
    a=form(minor(A,range(6)),e)
    if lam==1:return F(a,T)
    t=F(-1) if lam is None else lam/(1-lam)
    d=t.denominator
    h=len(A)-6
    W=shift([[d*x for x in row[6:]] for row in A[6:]],T*t.numerator)
    b=[d*sum(u*v for u,v in zip(row,e)) for row in A[6:]]
    I,det=inertia_det(W)
    assert I==(0 if t<0 else h)
    block=[r+[v] for r,v in zip(W,b)]+[b+[a*d]]
    return F(inertia_det(block)[1],det*d*T)


def quotient(f,e,lam):
    u=[Q(f,ZERO,lam,e,s) for s in (-1,1)]
    v=[Q(f,FULL,lam,e,s) for s in (-1,1)]
    assert 0<u[0]<=u[1] and 0<v[0]<=v[1]
    return u[0]/v[1],u[1]/v[0]


class IdealEnergyTests(unittest.TestCase):
    def test_shapes_and_geometry(self):
        assert S==10**18 and T==10**22
        assert sorted(DATA)==[U,V]
        for wide in (False,True):
            f=ie.Family(True,wide)
            assert set(DATA[f.key])=={ZERO,FULL}
            for k,g in DATA[f.key].items():
                assert len(g["omit"])==len(set(g["omit"]))==161
                assert min(g["omit"])>=0 and max(g["omit"])<9000
                active=set(f.slots(k))
                pairs=[[f.ident[i],f.ident[j]] for i,j in sorted(f.framework()[3])
                       if i in active and j in active]
                assert g["joint"]["pairs"]==pairs
                assert len(pairs)==(4 if wide else 6)
                for mode in ("cos","rad","joint"):
                    z=g[mode]
                    if mode!="joint":
                        assert inertia_det(shift(z["affine"],-6))[0]==6
                    if "C" in z:
                        n=len(z["C"])
                        assert 0<z["radius"]<=100
                        assert z["C"]==list(map(list,zip(*z["C"])))
                        assert n==(6+len(pairs) if mode=="joint" else 6)
                        assert inertia_det(shift(z["C"],n*z["radius"]))[0]==n

    def test_hard_spectrum(self):
        # Brackets in units of 1e-10, all three of the ordered quantities
        # below are certified through the two extreme eigenvalues.
        intervals={(U,"cos"):(498,499,848490,848510,1700,1705),
                   (U,"rad"):(727,729,2130500,2130700,2920,2932),
                   (V,"cos"):(2233,2234,635870,635900,284,285),
                   (V,"rad"):(3226,3227,1048000,1048100,324,325)}
        for (family,mode),(a,b,c,d,lo,hi) in intervals.items():
            z=DATA[family][FULL][mode]
            assert spectrum(z,F(a,10**10),-1)==6
            assert spectrum(z,F(b,10**10),1)==5
            assert spectrum(z,F(c,10**10),-1)==1
            assert spectrum(z,F(d,10**10),1)==0
            assert F(c,b)>lo and F(d,a)<hi

    def test_clamped_and_free(self):
        for mode in ("cos","rad"):
            x,y=[DATA[f][FULL][mode] for f in (U,V)]
            def cert(z,sign):
                return shift(z["C"],6*sign*z["radius"])
            for j in (3,4,5):
                assert cert(x,-1)[j][j]>2*cert(y,1)[j][j]
            assert shear_free(cert(y,-1),4)>F(3,2)*shear_free(cert(x,1),4)
            assert cert(x,-1)[4][4]>68*shear_free(cert(x,1),4)
            # A given graph in two embeddings can change the sign of
            # the stiffness difference with direction.
            assert inertia_det(combine(cert(x,-1),cert(y,1),1,-1))[0]==3
            assert inertia_det(combine(cert(x,1),cert(y,-1),1,-1))[0]==3
            assert inertia_det(combine(cert(y,-1),cert(x,1),1,-530))[0]>=1
            assert inertia_det(combine(cert(x,-1),cert(y,1),1,-150))[0]>=1

    def test_rank_after_weak_contacts(self):
        for f,h in ((U,6),(V,4)):
            for k in (ZERO,FULL):
                W=minor(joint(f,k,-1),range(6,6+h))
                assert inertia_det(W)[0]==h
                assert inertia_det(shift(minor(joint(f,k,1),range(6,6+h)),-T))[0]==0
                B=minor(joint(f,k,-1),range(6))
                n0=inertia_det(shift(B,-T//10**7))[0]
                assert n0==(h if k==ZERO else 6)
            W=minor(joint(f,ZERO),range(6,6+h))
            gap=(1929,1931) if f==U else (299,301)
            assert inertia_det(shift(W,-gap[0]*10**7-1200))[0]==h
            assert inertia_det(shift(W,-gap[1]*10**7+1200))[0]==h-1

    def test_unique_order_boundary(self):
        for f in (U,V):
            coefficients(f)
            lower,upper=((F(17194,10**13),F(17195,10**13)) if f==U else
                         (F(41066,10**11),F(41067,10**11)))
            assert at_root(f,lower)==0 and at_root(f,upper)==1

    def test_no_coordinate_reversal(self):
        grid=[F(0),*(F(1,2**k) for k in range(40,-1,-1)),None]
        for f,b in ((U,F(95,100)),(V,F(29,100))):
            for l,u in zip(grid,grid[1:]):
                for e in BASIS:
                    assert Q(f,ZERO,u,e,1)<b*Q(f,FULL,l,e,-1)

    def test_distinct_load_reversals(self):
        for f,e,m,lo,hi in ((U,[-11,5,-2,-3,7,4],7,346,347),
                             (V,[-2,1,0,6,0,-13],6,116,117)):
            assert quotient(f,e,F(1,10**9))[1]<1
            assert quotient(f,e,F(1,10**5))[1]<1
            p,q=quotient(f,e,F(1,10**m))
            assert F(lo,100)<p<=q<F(hi,100)
        # A genuinely orthogonal simple shear with integer normal and
        # direction. The common strain normalization cancels.
        e=[6,-2,-4,-11,-6,-10]
        assert quotient(U,e,F(1,10**6))[1]<F(79,100)
        assert quotient(U,e,F(1,10**5))[0]>F(123,100)
        assert quotient(U,e,F(1,10**4))[0]>F(129,100)


if __name__=="__main__":
    unittest.main()
