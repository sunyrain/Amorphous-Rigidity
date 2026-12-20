"""Finite checks of ISOTROPIC.md. Python 3.9+, standard library only.

The switch test generates actual jittered coordinates, reconstructs all bonds
from the two cutoffs, and eliminates the pinned matrix over the integers.
Finite checks do not establish a stochastic limit or a continuum of moduli.
"""
import unittest
from itertools import product, combinations
from fractions import Fraction as Q
from math import gcd, sqrt, exp, cos, sin, pi
from collections import Counter, defaultdict
from random import Random


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def diff(x,y):
    return tuple(a-b for a,b in zip(x,y))


def cross(x,y):
    return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


UNIT=10**6
VECTORS=((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))


def switches(word, seed=883, scale=100, mono=False):
    """An isolated physical test piece, using fixed tetrahedra at the two ends.

    The left and right upper ends are attached to tetrahedra. Each lower end
    passes through a single atom. Alternate transverse axes on the two sides
    of each complete bipartite section keep its diagonal routes separated.
    Coordinates are integer millionths. Every special gap is near 1.10.
    """
    n=len(word)
    coords=[]
    signs=[]
    pinned=set()
    hinges=[]
    rng=Random(seed)

    def station(p, pivot=False, fixed=False, bit=None):
        for vector in ((0,0,0),) if pivot else VECTORS:
            if fixed:
                pinned.add(len(coords))
            if pivot:
                hinges.append(len(coords))
            coord=tuple(round((a+577*v)*scale/100)+rng.randrange(-3,4)
                        for a,v in zip(p,vector))
            coords.append(coord)
            tag=rng.randrange(2)
            signs.append(tag if bit is None else bit)

    def terminal(i, side):
        # side 0 is always the rigid termination.
        v=(1-2*side)*3_200_000
        return (5_700_000*i, v if i%2==0 else 0, v if i%2 else 0)

    for i in range(n+1):
        if i in (0,n):
            station((5_700_000*i,0,0),fixed=True)
            for side in (0,1):
                x,y,z=terminal(i,side)
                for step in range(1,5):
                    station((x,y*step//5,z*step//5),pivot=(side==1 and step==2))
        for side in (0,1):
            station(terminal(i,side))
        if i==n:
            break
        for a,b in product((0,1),repeat=2):
            p,q=terminal(i,a),terminal(i+1,b)
            # Fuse contacts at 0.425 and 0.575 of span; the other gaps are 0.085.
            for j in range(1,11):
                t=17*j+(13 if j>5 else 0)
                pos=tuple(a0+(a1-a0)*t//200 for a0,a1 in zip(p,q))
                bit=int((a^b)==word[i]) if j in (5,6) else None
                if mono and bit==0:
                    delta=diff(q,p)
                    leg=sqrt(dot(delta,delta))
                    pos=add(pos,tuple(round((1 if j==6 else -1)*0.10*UNIT*x/leg)
                                      for x in delta))
                station(pos,bit=bit)
    if mono:
        signs=[1]*len(signs)
    return coords,signs,pinned,hinges


def physical_edges(coords,signs):
    """Only the two observable labels and distance select the edges."""
    edges=[]
    cells=defaultdict(list)
    step=1_200_000
    offsets=list(product(range(-1,2),repeat=3))
    for i,p in enumerate(coords):
        key=tuple(a//step for a in p)
        for off in offsets:
            for j in cells.get(add(key,off),[]):
                d=diff(p,coords[j])
                if dot(d,d) <= (step if signs[i] or signs[j] else UNIT)**2:
                    edges.append((j,i,d))
        cells[key].append(i)
    return edges


def primitive_rank(rows):
    """Exact integer elimination over Q with primitive row normalization."""
    pivots={}
    for row in rows:
        while row:
            k=min(row)
            if k not in pivots:
                pivots[k]=row
                break
            b=pivots[k]
            x,y=row[k],b[k]
            tmp={j:y*row.get(j,0)-x*b.get(j,0) for j in b.keys() | row.keys()}
            tmp={j:v for j,v in tmp.items() if v}
            g=gcd(*tmp.values()) if tmp else 1
            row={j:v//g for j,v in tmp.items()}
    return len(pivots)


def pinned_rank(points, pinned, edges):
    order={i:j for j,i in enumerate(sorted(set(range(len(points)))-pinned))}
    rows=[]
    for i,j,d in edges:
        row={3*order[p]+h:s*a for p,s in ((i,-1),(j,1)) if p in order
             for h,a in enumerate(d) if a}
        if row:
            rows.append(row)
    # Eliminate one spatial slice at a time.
    rows.sort(key=lambda row: (max(row),len(row)))
    return primitive_rank(rows)


def pivot_motion(points,pinned,hinges,edges):
    """Find the putative free component without consulting any switch bit."""
    neighbours=defaultdict(set)
    for i,j,_ in edges:
        neighbours[i].add(j)
        neighbours[j].add(i)
    closed=set(pinned)|set(hinges)
    todo=list(pinned)
    while todo:
        item=todo.pop()
        for k in neighbours[item]-closed:
            closed.add(k)
            todo.append(k)
    a,b=(points[i] for i in hinges)
    motion=[(0,0,0) if i in closed else cross(diff(b,a),diff(p,a))
            for i,p in enumerate(points)]
    assert all(dot(d,diff(motion[i],motion[j]))==0 for i,j,d in edges)
    return motion


def fixture(word,seed=883,scale=100,mono=False):
    points,signs,pinned,hinges=switches(word,seed,scale,mono)
    assert len(set(points))==len(points)
    edges=physical_edges(points,signs)
    ncols=3*(len(points)-len(pinned))
    rank=pinned_rank(points,pinned,edges)
    motion=pivot_motion(points,pinned,hinges,edges)
    assert any(any(v) for v in motion)==(sum(word)%2==0)
    return len(points),len(edges),ncols,rank


def beam_trial(n,seed=427):
    """Actual stretch energy in one straight arm of the four-segment trial.

    Unit transverse displacement and zero end rotations. We also evaluate a
    control omitting the rotational correction on actual positions.
    """
    pts=[]
    vel=[]
    plain=[]
    rng=Random(seed)
    length=0.64*n
    for j in range(n+1):
        t=j/n
        yshift=t*t*(3-2*t)
        angular=6*t*(1-t)/length
        for vertex in VECTORS:
            r=tuple(577*v+rng.randint(-3,3) for v in vertex)
            pts.append(add(r,(j*640000,0,0)))
            vel.append((-angular*r[1]/UNIT,yshift+angular*r[0]/UNIT,0))
            plain.append((0,yshift,0))
    edges=physical_edges(pts,[1]*len(pts))
    assert len(edges)==6*(n+1)+16*n
    def energy(field):
        return sum(dot(diff(field[j],field[i]),d)**2/dot(d,d) for i,j,d in edges)
    return length,energy(vel),energy(plain)


def parity_prob(n, pos, parity):
    return Counter(tuple(w[i] for i in pos) for w in product((0,1),repeat=n)
                   if sum(w)%2==parity)


def gate_lengths():
    """Finite signatures of ordered gate offsets before generic 3D placement."""
    tags={}
    for family in range(7):
        ids=range(4*family+1, 4*family+5)
        axis2=1 if family in (0,1,2,6) else 2
        for i,j in product(ids,repeat=2):
            delta=(1000*j+j*j)-(1000*i+i*i)
            tags[(i,j)]=axis2*(1+Q(delta,5000000))**2
    return tags


def bead_active(gap, scale, sign):
    """Bounds on all cross distances for an independently perturbed gate."""
    radius=Q(1,1000)*scale+Q(1,100000)
    lo=gap*scale-2*radius
    hi=gap*scale+2*radius
    cutoff=Q(6,5) if sign else Q(1)
    assert hi<cutoff or lo>cutoff
    return hi<cutoff


def staggered_arms(D):
    """Check actual occupied integer track indices over multiple periods."""
    visited=set()
    for z,h in product(range(-3*D,3*D+1),range(-2,3)):
        s=2*D*h+z%(2*D)
        for r in range(D+1):
            sites=(('out',s,z+r),('top',s+r,z+D),('back',s+D,z+D-r),
                   ('bottom',s+D-r,z))
            for site in sites:
                assert site not in visited,(site,z,h)
                visited.add(site)
    return len(visited)


def trace_quadrature(J,count):
    grid=[Q(2*i+1,2) for i in range(2*J,6*J)]
    kept=[z for i,z in enumerate(grid) if i%(2*J)<count or i%(2*J)>=2*J-count]
    w=Q(4*J,count)
    # Work with the tensor product of the two lists, avoiding a quadratic loop.
    mass=w*len(grid)*len(kept)
    u_moment=w*sum(grid)*len(kept)
    z_moment=w*len(grid)*sum(kept)
    square_mass=w**2*len(grid)*len(kept)
    return mass,u_moment,z_moment,square_mass


class IsotropicChecks(unittest.TestCase):
    def test_all_four_bit_pinned_matrices(self):
        # The same labels and signs are not supplied to rank elimination.
        groups=Counter()
        for word in product((0,1),repeat=4):
            n,edges,dof,rank=fixture(word)
            self.assertEqual((n,edges,dof),(746,5681,2214))
            self.assertEqual(dof-rank,int(sum(word)%2==0))
            groups[rank]+=1
        self.assertEqual(groups,{2213:8,2214:8})

    def test_two_bit_pinned_matrices(self):
        for word in product((0,1),repeat=2):
            n,edges,dof,rank=fixture(word)
            self.assertEqual((n,edges,dof),(410,3149,1206))
            self.assertEqual(dof-rank,int(sum(word)%2==0))

    def test_one_species_and_scaling(self):
        for scale,word in product((99,101),((0,1),(1,1))):
            n,edges,dof,rank=fixture(word,seed=93,scale=scale,mono=True)
            self.assertEqual(dof-rank,int(sum(word)%2==0))

    def test_parity_invisibility_and_first_difference(self):
        for n in range(3,9):
            for k in range(n):
                for pos in combinations(range(n),k):
                    a=parity_prob(n,pos,0)
                    b=parity_prob(n,pos,1)
                    self.assertEqual(a,b)
                    self.assertEqual(len(a),2**k)
                    self.assertEqual(set(a.values()),{2**(n-1-k)})
            a,b=(parity_prob(n,range(n),s) for s in (0,1))
            self.assertEqual((a[(0,)*n],b[(0,)*n]),(1,0))

    def test_padding_parity_and_site_balance(self):
        for n in (4,5,6,7):
            for A in (1,3,5):
                D=A*(n+4)*3
                self.assertEqual((D-n)%2,0)
                self.assertEqual(D//(A*(n+4)),3)
                for j in range(3):
                    start=D+2+j*A*(n+4)
                    self.assertGreaterEqual(start,D+2)
                    self.assertLessEqual(start+n,2*D-2)
                for parity in (0,1):
                    self.assertEqual(parity_prob(n,[0],parity),{(0,):2**(n-2),(1,):2**(n-2)})

    def test_margins_for_two_cutoffs_and_one_cutoff(self):
        for s in (Q(99,100), Q(101,100)):
            self.assertFalse(bead_active(Q(11,10),s,0))
            self.assertTrue(bead_active(Q(11,10),s,1))
            self.assertFalse(bead_active(Q(13,10),s,1))
            self.assertTrue(bead_active(Q(65,100),s,0))
            self.assertFalse(bead_active(Q(128,100),s,1))
            self.assertGreater(Q(45,100)*s-2*(s/1000+Q(1,100000)),0)
            for a,b in product((Q(11,10),Q(13,10)),repeat=2):
                offsets=[(sa*a+sb*b)/2 for sa,sb in product((-1,1),repeat=2)]
                self.assertEqual(any(abs(x-Q(11,10))<Q(1,40) for x in offsets),a==b==Q(11,10))

    def test_all_ordered_distance_signatures(self):
        tags=gate_lengths()
        counts=Counter(tags.values())
        self.assertEqual(len(tags),7*16)
        self.assertEqual(len(counts),7*12+2)
        for (i,j),x in tags.items():
            if i!=j:
                self.assertEqual(counts[x],1)
        self.assertLess(Q(2*(1000*28+28**2)**2,5000000**2),Q(1,100)**2)

    def test_staggered_arms_disjoint(self):
        for D in (4,5,7,10,17,24,32):
            self.assertEqual(staggered_arms(D), (6*D+1)*5*4*(D+1))

    def test_cubature_and_square_cost(self):
        for J in (3,7,12,31,53):
            for c in (1,J//2,J):
                m,u,z,ss=trace_quadrature(J,c)
                self.assertEqual(m,(8*J)**2)
                self.assertEqual(u,4*J*m)
                self.assertEqual(z,u)
                self.assertEqual(ss,m*4*J/c)

    def test_corrected_bending_energy(self):
        corrected=[]
        for n in (8,16,32,64):
            L,E,plain=beam_trial(n)
            self.assertTrue(E>0 and E<plain)
            corrected.append(E*L**3)
        self.assertLess(max(corrected),2*min(corrected))

    def test_five_shears_and_six_readouts(self):
        # The engineering cross components and two independent diagonal differences.
        for xx,yy,xy,xz,yz in product((-2,1,3),repeat=5):
            zz=-xx-yy
            coeffs=(2*xy,2*xz,2*yz,2*xx,2*yy)
            a,b,c,d,e=coeffs
            self.assertEqual((d/2,e/2,-(d+e)/2,a/2,b/2,c/2),(xx,yy,zz,xy,xz,yz))
            readings=xx,yy,zz,xx+yy+2*xy,xx+zz+2*xz,yy+zz+2*yz
            i,j,k,l,m,n=readings
            self.assertEqual(((l-i-j)/2,(m-i-k)/2,(n-j-k)/2),(xy,xz,yz))

    def test_stripe_overlap_bound(self):
        for beta in (Q(1,5),Q(1,16),Q(1,32)):
            ds=[beta**j for j in range(1,6)]
            overlap=Q(0)
            for bits in product((0,1),repeat=5):
                if not any(bits):
                    continue
                w=Q(1)
                for b,d in zip(bits,ds):
                    w*=d if b else (1-d)
                j=max(i for i,b in enumerate(bits) if b)
                overlap+=w*sum(1/ds[i]**2 for i in range(j) if bits[i])
            upper=sum(ds[j]/ds[i] for i,j in combinations(range(5),2))
            self.assertLessEqual(overlap,upper)
            self.assertLessEqual(upper,10*beta)
            self.assertLessEqual(2*beta**6*sum(1/d for d in ds),10*beta)

    def test_switch_coupling(self):
        for x,y in product((Q(1,37),Q(3,8),Q(1,2),Q(17,18)),repeat=2):
            up=max(0,(y-x)/(1-x))
            down=max(0,(x-y)/x)
            self.assertEqual(x*(1-down)+(1-x)*up,y)
            self.assertLessEqual(max(up,down),abs(x-y)/min(x,1-x))

    def test_polynomial_filter_bound(self):
        for n in (2,3,5,51,128):
            for i in range(1,1001):
                t=i*pi/1000
                s=sin(n*t/2)/(n*sin(t/2))
                self.assertLessEqual(s*s,1+1e-12)
                self.assertLessEqual(n*n*(1-cos(t))/2*s*s,1+1e-10)


if __name__=='__main__':
    for n in (8,16,32,64):
        L,E,plain=beam_trial(n)
        print(f"steps {n:2d}   L {L:6.2f}   E {E:.9g}   L^3 E {L**3*E:.9g}   E_translation {plain:.9g}")
    unittest.main(verbosity=2)
