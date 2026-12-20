"""Exact finite checks for the three claims in PROOFS.md. Standard library only.

Run from the project root with python3 checks/certificates.py.
These checks are not an infinite-volume proof. The continuum of frequencies,
ergodicity, subspace projection and the order of limits are proved in the text.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod, factorial
import unittest

# Intervals for squared lengths, in hundredths.
BASE = (100, 108, 116)
RULES = ((100, 103, 'all'), (108, 111, 'equal'), (116, 119, 'all'),
         (208, 214, 'one'), (216, 222, 'all'), (224, 230, 'one'))
BOUNDS = (F(1), F(11, 10))


def allowed(d2, s, t):
    """Physical rule uses only squared distance and two visible species."""
    for low, high, mode in RULES:
        if low <= 100*d2 <= high:
            return mode == 'all' or (mode == 'equal' and s == t) or (
                mode == 'one' and s == t == 1)
    return False


def law_pair(m, t, h):
    """Return the two atomic p laws and the common active-column mean."""
    n = m+1
    theta = F(1, 32*t)
    assert m >= 3 and 0 <= h <= theta
    gamma = 1 - F(20*(n+1)+12*n+5, 160*(n+1))
    mean = (F(1, 5)-2*h*gamma)/(1-h)
    nodes = [F(0), F(1, 16*m*m)]+[F(j*j, m*m) for j in range(1, m+1)]
    weights = [1/prod(x-y for y in nodes if y != x) for x in nodes]
    weights = [w/weights[0] for w in weights]
    pos = sum(w for w in weights if w > 0)
    assert pos == -sum(w for w in weights if w < 0)
    assert pos <= F(19, 15)
    for j in range(1, m+1):
        expected = F(2*factorial(m)**2,
                     (16*j*j-1)*factorial(m+j)*factorial(m-j))
        assert abs(weights[j+1]) == expected
    laws = []
    for sign in (1, -1):
        nu = {x:sign*w/pos for x,w in zip(nodes, weights) if sign*w > 0}
        mu = sum(x*v for x,v in nu.items())
        star = (mean-F(3,4)*mu)/(F(1,4)-theta)
        assert nodes[1] <= star <= 1
        result = Counter({x:F(3,4)*v for x,v in nu.items()})
        result[0] += theta
        result[star] += F(1,4)-theta
        assert sum(result.values()) == 1 and min(result.values()) > 0
        assert (1-h)*sum(x*v for x,v in result.items())/2+h*gamma == F(1,10)
        laws.append(result)
    return laws, mean


# In a block of type C. Coordinates on the eight-cycle are (x,z).
PERIMETER = ((4,1),(5,1),(6,1),(6,2),(6,3),(5,3),(4,3),(4,2))
RETURN = (2,1)
CAP = (3,1)


def switch_layers(word):
    """Sequence in the y direction. No implicit identification of endpoints."""
    layers = [[CAP], [PERIMETER[0], PERIMETER[4], RETURN]]
    for bit in word:
        for j in range(1, 5):
            # Canonical endpoint order is A,B, even after a swap.
            r = j*bit if j<4 else 0
            layers.append([PERIMETER[r], PERIMETER[(r+4)%8], RETURN])
    return layers+[[CAP], []]


def motif(word, base_layers=0):
    """One x,z tile, plus optional pair of full lower xy sheets for a free-rank check."""
    layers = switch_layers(word)
    points = {}
    for x,y,z in product(range(8), range(len(layers)), range(-base_layers, 5)):
        points[x,y,z] = int(x == 0 or z < 0 or (x,z) in layers[y])
    return points


def distances(n, axis):
    # Variable rational gaps in [1,sqrt(1.03)], [sqrt(1.08),sqrt(1.11)],
    # [sqrt(1.16),sqrt(1.19)]. Integers are lengths in 1/1000.
    steps = ((1001,1013), (1040,1052), (1078,1090))[axis]
    return sum(steps[j%2] for j in range(n))


def physical_graph(points):
    """Generate edges using the physical distance table. No logical wires."""
    loc = {p:tuple(distances(a+2,d) for d,a in enumerate(p)) for p in points}
    edges = []
    # Non-unit index offsets are excluded by the hard core and cutoff.
    for p in points:
        for off in product((-1,0,1), repeat=3):
            if off <= (0,0,0):
                continue
            q = tuple(x+y for x,y in zip(p,off))
            if q not in points:
                continue
            v = tuple(a-b for a,b in zip(loc[p],loc[q]))
            if allowed(F(sum(a*a for a in v), 10**6), points[p], points[q]):
                edges.append((p,q,v))
    return edges


def scalar_components(points, edges, s):
    parent = {p:p for p in points if points[p] == s}

    def root(p):
        while p != parent[p]:
            parent[p] = parent[parent[p]]
            p = parent[p]
        return p

    for p,q,v in edges:
        if v[1]:
            assert points[p] == points[q]
            if points[p] == s:
                parent[root(p)] = root(q)
    return len({root(p) for p in parent})


def exact_free_rank(points, edges):
    """Full 3N-column length matrix over Q by primitive integer elimination.

    Multiply each row by its own nonzero length and by 1000. Dividing intermediate
    rows by the gcd controls integer size. No mod-prime or floating-point rank.
    """
    order = {p:j for j,p in enumerate(sorted(points, key=lambda p:(p[1],p[0],p[2])))}
    pivots = {}
    n = len(points)
    # Use up the x,z columns first. The pivot rule does not assume a rank formula.
    offsets = (0, 2*n, n)
    for p,q,v in sorted(edges,key=lambda e:sum(x != 0 for x in e[2])):
        row = {}
        for d,a in enumerate(v):
            if a:
                row[offsets[d]+order[p]] = a
                row[offsets[d]+order[q]] = -a
        while row:
            k = min(row)
            if k not in pivots:
                pivots[k] = row
                break
            saved = pivots[k]
            a,b = saved[k],row[k]
            new = {c:a*row.get(c,0)-b*saved.get(c,0) for c in row.keys()|saved.keys()}
            div = gcd(*new.values())
            row = {c:x//div for c,x in new.items() if x}
    return len(pivots)


def audit_free_ranks(n, verbose=False, base_layers=2):
    rows = []
    for word in product((0,1), repeat=n):
        points = motif(word,base_layers=base_layers)
        edges = physical_graph(points)
        c0,c1 = [scalar_components(points,edges,s) for s in (0,1)]
        r = exact_free_rank(points, edges)
        assert c1 == 1 + 2-sum(word)%2
        # Here two lower sheets, the x=0 sheet and xz triangulations are present.
        if base_layers == 2:
            assert r == 3*len(points)-6-c0-(c1-1)
        rows.append((word, len(points), len(edges), c0,c1,r))
    if verbose:
        print("word  atoms  bonds  c0  c1  free_rank")
        for w,*vals in rows:
            print(''.join(map(str,w)), *vals)
    return rows


def parity_marginals(n, subset, parity):
    return Counter(tuple(w[i] for i in subset) for w in product((0,1),repeat=n)
                   if sum(w)%2 == parity)


def diff_count_y(layers):
    return sum(len(set(q)-set(p)) for p,q in zip([[]]+layers, layers))


def grid_neighbours(layer, next_layer):
    return {(i,j) for i,(x,z) in enumerate(layer) for j,(u,w) in enumerate(next_layer)
            if abs(x-u)+abs(z-w) <= 1}


class Certificates(unittest.TestCase):
    def test_local_rules(self):
        # Includes the ends of every allowed distance band.
        for a in product(range(3),repeat=3):
            if sum(a)==0:
                continue
            low = sum(n*n*b for n,b in zip(a,BASE))
            high = sum(n*n*(b+3) for n,b in zip(a,BASE))
            covered = [(l,r) for l,r,_ in RULES if not (high<l or low>r)]
            if sum(a)>2 or max(a)>1:
                self.assertGreater(low,256)
                self.assertFalse(covered)
                continue
            self.assertEqual(covered,[(low,high)])
            for s,t in product((0,1),repeat=2):
                expected = (not a[1] or (sum(a)==1 and s==t) or s==t==1)
                for band in (low,high):
                    self.assertEqual(allowed(F(band,100),s,t), expected)
        for d,b in enumerate(BASE):
            for i in range(2):
                g=F(distances(i+1,d)-distances(i,d),1000)
                self.assertTrue(b <= 100*g*g <= b+3)

    def test_moments_and_labels(self):
        for m in (3,4,5,9,19,31):
            for t in (1,2,59):
                for h in (0,F(1,32*t)):
                    laws, mean = law_pair(m,t,h)
                    self.assertGreaterEqual(laws[0][0], F(45,76))
                    self.assertEqual(laws[1][0], F(1,32*t))
                    self.assertTrue(F(1,8) <= mean <= F(1,5))
                    for a in range(m+1):
                        # Probability of any specified word with a zeros.
                        self.assertEqual(*[sum(v*x**a*(1-x)**(m-a)
                                               for x,v in law.items()) for law in laws])
                    self.assertNotEqual(*[sum(v*x**(m+1)
                                              for x,v in law.items()) for law in laws])

    def test_switch_marginals(self):
        for n in (4,5,7):
            for missing in range(n):
                seen=[j for j in range(n) if j!=missing]
                self.assertEqual(parity_marginals(n,seen,0),parity_marginals(n,seen,1))

    def test_wire_turns_and_caps(self):
        for n in range(1,8):
            for w in product((0,1),repeat=n):
                layers = switch_layers(w)
                self.assertEqual(len(layers),4*(n+1))
                self.assertEqual(sum(map(len,layers)),12*n+5)
                self.assertEqual(diff_count_y(layers),5+8*sum(w))
                self.assertEqual(grid_neighbours(layers[0],layers[1]),{(0,0),(0,2)})
                self.assertEqual(grid_neighbours(layers[-3],layers[-2]),{(2,0),(0,0)})
                strand = 0
                for a,b in zip(layers[1:-3],layers[2:-2]):
                    joins = grid_neighbours(a,b)
                    self.assertEqual({j for i,j in joins},{0,1,2})
                    self.assertEqual({i for i,j in joins},{0,1,2})
                    self.assertIn((2,2),joins)
                    self.assertEqual(len(joins),3)
                    strand = dict(joins)[strand]
                self.assertEqual(strand,sum(w)%2)
                self.assertFalse(layers[-1])
                self.assertTrue(all(2<=x<=6 and 1<=z<=3 for s in layers for x,z in s))

    def test_slab_contacts(self):
        # Independent words in adjacent x,z cells and arbitrary y offset.
        corners = set(PERIMETER)|{RETURN,CAP}
        for x,z in corners:
            self.assertGreaterEqual(min(x,8-x),2)
            self.assertGreaterEqual(min(z+1,5-z),2)
        for a,b in product(range(-1,2),repeat=2):
            if not (a or b):
                continue
            self.assertFalse(grid_neighbours(list(corners),
                                             [(x+8*a,z+5*b) for x,z in corners]))

    def test_three_dimensional_free_ranks(self):
        # A slab with two complete base sheets has one unit of mean rank contrast.
        data = audit_free_ranks(2)
        self.assertEqual([row[-1] for row in data],[1969,1962,1962,1953])
        for col in (1,2,3):
            self.assertEqual(data[0][col]+data[3][col], data[1][col]+data[2][col])
        self.assertEqual(data[1][-1]+data[2][-1]-data[0][-1]-data[3][-1],2)
        thin = audit_free_ranks(2,base_layers=1)
        self.assertEqual([row[-1] for row in thin],[1671,1663,1663,1655])
        self.assertEqual(thin[1][-1]+thin[2][-1]-thin[0][-1]-thin[3][-1],0)

    def test_rectangular_identity(self):
        # Bilinear shear functional on four corners, checked on all coordinate
        # basis vectors, keeping the common diagonal length multiplier.
        for a,b in product(BOUNDS+(F(104,100),),repeat=2):
            self.assertGreaterEqual(2*a*b/(a*a+b*b), F(99,100))
            for m in range(8):
                u0,v0,u1,v1,u2,v2,u3,v3=[int(j==m) for j in range(8)]
                # order lower-left, lower-right, upper-left, upper-right
                plus = a*(u3-u0)+b*(v3-v0)
                minus = a*(u1-u2)-b*(v1-v2)
                avg = (u3+u2-u1-u0)/(2*b)+(v3+v1-v2-v0)/(2*a)
                self.assertEqual(plus-minus,2*a*b*avg)
        self.assertGreaterEqual(F(10,11)**3,F(3,4))

    def test_midpoint_resets(self):
        # Odd x columns can be zero. Between them both active endpoints
        # must select exactly the same middle point in physical coordinates.
        for bits in product((0,1),repeat=7):
            marks = [0,1]+[s for b in bits for s in (b,1)]+[0]
            f=[]
            for j,s in enumerate(marks):
                if s:
                    left = max(i for i in range(j) if marks[i]==0)
                    right = min(i for i in range(j+1,len(marks)) if marks[i]==0)
                    f.append(F(distances(left,0)+distances(right,0),2))
                else:
                    f.append(distances(j,0))
            for j in range(len(marks)-1):
                if marks[j] and marks[j+1]:
                    self.assertEqual(f[j],f[j+1])
        self.assertLess(F(1,100)+2*F(103,100),F(21,10))

    def test_ramps(self):
        for width in (1,2,4,19,25,33,432):
            height = 2*width+7
            ramp = [min(F(s,width),F(height-1-s,width),1) for s in range(height)]
            self.assertEqual(ramp[0],0)
            self.assertEqual(ramp[-1],0)
            self.assertEqual(sum((1-a)**2 for a in ramp),
                             F((width+1)*(2*width+1),3*width))
            self.assertEqual(sum((a-b)**2 for a,b in zip(ramp,ramp[1:])),F(2,width))
        for m,t in product((3,4,16,31),(1,2,87)):
            d=F(1,16*m*m)
            height=120*t/d
            width=3/d
            self.assertLess(2*width,height)
            self.assertEqual(height,1920*t*m*m)
            self.assertEqual(height%5,0)
            worst=(width+1)*(2*width+1)/(3*width)+F(21,5)/d**2/width
            self.assertLess(worst,F(7,2)/d)
            self.assertLess(worst/height,F(1,32*t))

    def test_one_hundred_layers(self):
        hard={0:F(11,25),F(3,10):F(18,35),1:F(8,175)}
        soft={0:F(1,35),F(1,10):F(4,5),F(7,10):F(6,35)}
        mom=lambda law,j: sum(w*p**j for p,w in law.items())
        for law in hard,soft:
            self.assertEqual([mom(law,j) for j in range(4)],
                             [1,F(1,5),F(23,250),F(149,2500)])
        self.assertNotEqual(mom(hard,4),mom(soft,4))
        self.assertLess(F(1,20),F(9,5)*soft[0])
        upper=soft[0]
        for p,s,expected in [(F(1,10),25,F(4089,125)), (F(7,10),4,F(183,56))]:
            cost = (1-p)*F((s+1)*(2*s+1),3*s)+F(21,5)/p**2/s
            self.assertEqual(cost,expected)
            upper+=soft[p]*cost/100
        self.assertEqual(upper,F(3624401,12250000))
        self.assertGreater(F(9,10)*hard[0]-upper,F(1,10))
        # Enumerate all closed x-projections at length 11, allowing zero steps.
        # Padding by zeros includes all shorter walks as well.
        for steps in product((-1,0,1),repeat=11):
            if sum(steps):
                continue
            location=0
            visited={0}
            for a in steps:
                location+=a
                visited.add(location)
            for phase in (0,1):
                self.assertLessEqual(sum(v%2==phase for v in visited),3)

    def test_thresholds(self):
        self.assertGreater(F(9,10)*F(31,32)*F(45,76),F(1,2))
        self.assertLess(3*F(1,32),F(1,8))
        self.assertGreater(min(F(3,32), F(9,5)*F(31,32*32), F(9,40)), F(1,20))

    def test_normalized_fejer_bounds(self):
        # Algebraic evaluation with the Chebyshev recurrence. Spectral upper 36.
        for z in [F(i,4) for i in range(145)]:
            x = 1-2*z/36
            cosj = [F(1),x]
            for j in range(2,28):
                cosj.append(2*x*cosj[j-1]-cosj[j-2])
            for n in (1,2,3,4,6,13,27):
                val = (F(n)+2*sum((n-j)*cosj[j] for j in range(1,n)))/(n*n)
                self.assertTrue(0<=val<=1)
                if z==0:
                    self.assertEqual(val,1)
                else:
                    self.assertEqual(val,(1-cosj[n])/((1-x)*n*n))
                    self.assertLessEqual(z*val,F(36,n*n))
        self.assertEqual(F(13,32)-F(36,180),F(33,160))
        self.assertEqual(F(13,32)/36,F(13,1152))

    def test_component_inclusion_exclusion(self):
        from math import comb
        # An endpoint outside a j-tuple is counted once, even if it touches
        # several vertices. This verifies the multiplicity in the cutoff test.
        for j in range(1,8):
            for count in range(10*j+1):
                poly=sum((-1)**a*comb(count,a) for a in range(10*j+1))
                self.assertEqual(poly,int(not count))
        for k in range(3,201):
            self.assertLessEqual(11*(k//11),k)
            self.assertLess(F(1,k//11+1),F(11,k))

    def test_averaged_rank_formula(self):
        # Independent finite check of rank interpolation and bounds.
        for k,L in ((2,3),(3,4),(9,3),(7,13)):
            m=max(k,L)
            n=m+1
            v=160*(n+1)
            h=F(1,32)
            self.assertEqual(20*(n+1)+12*n+5,32*n+25)
            f0=h*(4*n+7)/v
            f1=h*(4*n+6)/v
            self.assertEqual(f0-f1,F(1,5120*(m+2)))
            if n>10:
                continue
            for parity in range(2):
                total=count=0
                for w in product((0,1),repeat=n):
                    if sum(w)%2==parity:
                        total+=diff_count_y(switch_layers(w))+2-parity
                        count+=1
                self.assertEqual(h*total/(v*count),[f0,f1][parity])


if __name__ == '__main__':
    unittest.main(verbosity=2)
