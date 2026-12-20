"""Finite arithmetic and geometry checks for research/CHEMICAL_SWITCH.md.

Only the Python standard library is needed. The infinite-volume assertions
in the paper are analytical. No estimated percolation threshold is used.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from random import Random
import unittest


def recipe(n, d, tau):
    assert n % 2 == 1 and n >= 3 and d > 0
    K = 1 << (n-1)
    h = 64*n*d
    groups = F(37, h)
    rich = 82 - F(8, h*K)
    poor = 44 - 32*tau - F(8, h)*(n-2+F(1, K))
    fixed = F(407, 8) - groups*(n-F(1, K))/2
    return K, 8*K*h, groups, rich, poor, fixed


def y(t, tau):
    return 1 - (F('0.25') + t + F('0.004625')*tau)/F('0.29646875')


def trigger(m, j, t, tau):
    p = y(t, tau)
    a, b = p.numerator, p.denominator
    return F(sum(comb(m,i)*a**i*(b-a)**(m-i) for i in range(j,m+1)), b**m)


def transport(bits, d):
    n = len(bits)
    size = (2*n-1)*d
    signs = [0]*size
    for i, val in enumerate(bits):
        signs[2*i*d] = val
        if i:
            signs[(2*i-1)*d] = -1
    pivot = bits.index(0) if not all(bits) else n-1
    F2, F3 = [0]*(size+1), [0]*size
    occupied = set()
    for i, val in enumerate(bits):
        if not val or i == pivot:
            continue
        lo, hi = sorted((2*i*d, (2*i+(1 if i < pivot else -1))*d))
        s = signs[hi]
        assert signs[lo] == -s and abs(s) == 1
        for j in range(lo,hi+1):
            assert j not in occupied
            occupied.add(j)
            F2[j] = 2*s*(j > lo)
            F3[j] = signs[j]-F2[j]
    result = []
    for j, sign in enumerate(signs):
        assert max(abs(F2[j]), abs(F3[j])) <= 2
        a = sign - F2[j] - F3[j]
        b = sign + F2[j+1] + F3[j]
        assert a == b
        result.append(a)
    return result


def prisms(n):
    a = 1 << ((n-3)//2)
    s = a*n
    # Half-open intervals. Chebyshev nearest neighbors meet as closed boxes.
    nodes = {None: ((0,18*s),)*3}
    for axis in range(3):
        for i,j,l in product(range(2*a), range(2*a), range(n)):
            box = [None]*3
            box[axis] = (18*s+6*a*l, 18*s+6*a*(l+1))
            box[(axis+1)%3] = ((9*i+2)*n, (9*i+7)*n)
            box[(axis+2)%3] = ((9*j+2)*n, (9*j+8)*n)
            nodes[axis,i,j,l] = tuple(box)
    return s, nodes


def contact(left, right):
    # -1 disjoint, 0 overlapping interiors, 1 face, 2 edge, 3 corner
    count = 0
    for (a,b),(c,d) in zip(left, right):
        if a > d or c > b:
            return -1
        count += int(a == d or c == b)
    return count


def finite_pressure(graph, n, rank_only=False):
    # Evaluate the six-forest partition formula on all induced subgraphs.
    W = [0]*(1<<n)
    R = [0]*(1<<n)
    saturated = []
    for mask in range(1,1<<n):
        W[mask] = sum(w for edge,w in graph.items() if edge & mask == edge)
        full = 6*(bin(mask).count('1')-1)
        r = full
        left = (mask-1) & mask
        while left:
            right = mask ^ left
            r = min(r, R[left]+R[right]+W[mask]-W[left]-W[right])
            left = (left-1) & mask
        R[mask] = r
        if r == full:
            saturated.append(mask)
    if rank_only:
        return R[-1]
    maximal = [m for m in saturated if all(m == t or m & t != m for t in saturated)]
    assert sum(maximal) == (1<<n)-1
    assert all(not a & b for a,b in combinations(maximal,2))
    pieces = sum(W[m]-R[m] for m in maximal)
    return W[-1]-R[-1], pieces, maximal


class ChemicalSwitch(unittest.TestCase):
    def test_line_counts_and_pressure(self):
        for n,d,tau in product(range(3,22,2),(1,3,100),(-1,0,1)):
            K,period,G,E,L,T = recipe(n,d,tau)
            for num in (G,E,L,T):
                self.assertEqual((period*num).denominator,1)
                self.assertGreater(num,0)
            self.assertTrue(50 < T < 51)
            self.assertTrue(81 < E < 82)
            self.assertTrue(11 < L < 76)
            self.assertLess(G*(2*n-1)*d, 2)
            self.assertLess(G*n+T,373)
            self.assertLess(G*(n-1)+T,250)
            J = (37*E+16*(T+G*n/2))/256000
            P = (37*L+38*37+16*(T+G*(n-1)))/256000
            self.assertEqual(J,F('0.01503125'))
            self.assertEqual(J-P,F('0.004625')*tau)
            self.assertEqual(F('0.3115')-J,F('0.29646875'))
            ideal = lambda lam: (37*E+16*G*lam/K)/256000
            target = F('0.0118515625')
            self.assertEqual(ideal(F(1,2)), target)
            # The arithmetic requirement alone, before imposing witness radii.
            b = 16000*period
            self.assertLess(ideal(0)+F(16,b),target)
            self.assertGreater(ideal(1)-F(16,b),target)
            for t in (F('-0.24'),F(0),F('0.03')):
                self.assertTrue(0 < y(t,tau) < 1)
                Z = (F('0.3115')-J)*(1-y(t,tau))
                counts = [F('1.5615'), F('.125'), F('.127'),
                          J+F('.125')-P, F('.3115')-J-Z+P, Z]
                self.assertTrue(all(v>0 for v in counts))
                self.assertEqual(sum(counts),F('2.25'))
                Se = sum(v*r for r,v in enumerate(counts,1))
                self.assertEqual(Se,F('4.5')+t)
                q = sum(v*max(0,r-2) for r,v in enumerate(counts,1))/Se
                self.assertEqual(q,(F('1.5615')+t)/Se)
                self.assertGreater(target-max(J-P,0),0)
                if not t:
                    self.assertEqual(q,F('.347'))
                    self.assertEqual(F(1,4)/Se,F(1,18))

    def test_unfitted_critical_brackets(self):
        rows = [(6,28,1,'0.192','0.703','19.9009','19.9965'),
                (13,-9,-43,'0.1996','0.708','20.0320','20.1541')]
        for j,t1,t2,upper,lower,x1,x2 in rows:
            t1,t2 = F(t1,1000),F(t2,1000)
            for tau in (-1,0,1):
                self.assertTrue(trigger(50,j,t1,tau) < F(upper) < F(1,5))
                self.assertTrue(trigger(50,j,t2,tau) > F(lower) > F(7,10))
            self.assertLess(F(x1),F('112.5')/(F('5.625')+t1))
            self.assertGreater(F(x2),F('112.5')/(F('5.625')+t2))
        # exp(.7)>2 by four terms, hence log 2 < .7.
        c = F(7,10)
        self.assertGreater(1+c+c*c/2+c**3/6,2)

    def test_parity_and_transport(self):
        for n in (3,5,7,9,11):
            masks = list(product((0,1),repeat=n))
            for skip in range(n):
                table = [Counter(bits[:skip]+bits[skip+1:] for bits in masks
                                 if sum(bits)%2 == par) for par in [0,1]]
                self.assertEqual(table[0],table[1])
                self.assertEqual(len(table[1]),1<<(n-1))
            for bits in masks:
                for d in (1,2,n):
                    signs = transport(bits,d)
                    self.assertEqual(signs.count(1),int(all(bits)))
                    self.assertEqual(signs.count(-1),max(n-1-sum(bits),0))
            self.assertEqual(sum(all(bits) for bits in masks if sum(bits)%2),1)

    def test_open_prisms(self):
        for n in (3,5,7):
            s, blocks = prisms(n)
            step = 24*s
            self.assertEqual(len(blocks), 1+3*n*(1<<(n-1)))
            volume = 0
            for name,box in blocks.items():
                size = 1
                for x,z in box:
                    self.assertTrue(0<=x<z<=step)
                    size *= z-x
                volume += size*(2 if name is None else 1)
            self.assertEqual(volume, step**3)
            for (first,left),(second,right) in combinations(blocks.items(),2):
                if first is None:
                    meets = second[-1] == 0
                else:
                    meets = first[:3]==second[:3] and second[3]==first[3]+1
                self.assertEqual(contact(left,right),1 if meets else -1)
            for axis in range(3):
                low = [key for key,box in blocks.items() if box[axis][0]==0]
                high = {key for key,box in blocks.items() if box[axis][1]==step}
                self.assertEqual(low,[None])
                expected = {key for key in blocks if key is not None and
                            key[0]==axis and key[3]==n-1}
                self.assertEqual(high,expected)
                next_node = tuple((p+step*(i==axis),q+step*(i==axis))
                                  for i,(p,q) in enumerate(blocks[None]))
                for key in high:
                    self.assertEqual(contact(blocks[key],next_node),1)
                    for i,(x,z) in enumerate(blocks[key]):
                        if i != axis:
                            self.assertTrue(0 < x < z < step)

    def test_finite_pressure_localization(self):
        graph = {(1<<u)|(1<<v):4
                 for group in (range(4),range(4,8))
                 for u,v in combinations(group,2)}
        for link in range(5):
            graph[8|16] = link
            self.assertEqual(finite_pressure(graph,8),(12,12,[15,240]))
        rng = Random(2139)
        for _ in range(100):
            graph = {(1<<u)|(1<<v):rng.randrange(5)
                     for u,v in combinations(range(7),2)}
            total, pieces, _ = finite_pressure(graph,7)
            self.assertEqual(total,pieces)

    def test_measured_open_edge_bounds(self):
        for tau in (-1,0,1):
            self.assertGreater(trigger(50,6,F(),tau),F('.726'))
            self.assertLess(trigger(50,13,F(),tau),F('.078'))
        c = F('0.726')
        # exp(.726) > 1/(1-.516), exp(200*.21^2) > 1/.00015.
        for a,b in ((c,1/F('.484')),(200*F('.21')**2,1/F('.00015'))):
            term = bound = F(1)
            for i in range(1,32):
                term *= a/i
                bound += term
            self.assertGreater(bound,b)

    def test_pinned_ranks(self):
        # A finite analogue with three terminals. Each open link contributes
        # six capacities, each closed link only independent dangling branches.
        # This checks the sign and normalization of (S20), not the spatial lemma.
        for states in product((0,1),repeat=3):
            graph = Counter()
            anchors = 3
            label = list(range(anchors))
            for i,active in enumerate(states):
                u,v,w = i,(i+1)%anchors,anchors+i
                graph[(1<<u)|(1<<w)] += 6 if active else 3
                graph[(1<<v)|(1<<w)] += 6 if active else 3
                if active:
                    a,b = label[u],label[v]
                    label = [a if x==b else x for x in label]
            full = finite_pressure(graph,6,rank_only=True)
            contracted = Counter()
            for mask,w in graph.items():
                key = ((mask>>anchors)<<1) | 1
                contracted[key] += w
            pinned = finite_pressure(contracted,4,rank_only=True)
            self.assertEqual(full-pinned,6*(anchors-len(set(label))))

    def test_multiple_turns(self):
        # Exact conditional product identity for an arbitrary comparison level.
        roots = [F(1,4),F(1,3),F(1,2),F(2,3)]
        gamma0 = F(1,5)
        for p in roots+[F(1,8),F(3,8),F(5,8),F(7,8)]:
            actual = 0
            for bits in product((0,1), repeat=len(roots)):
                prob = p**sum(bits)*(1-p)**(len(roots)-sum(bits))
                shift = F(1,10)
                for v,x in zip(bits,roots):
                    shift *= v-x
                self.assertTrue(0<gamma0+shift<1)
                actual += prob*(gamma0+shift)
            prediction = F(1,10)
            for x in roots:
                prediction *= p-x
            self.assertEqual(actual,gamma0+prediction)


if __name__ == '__main__':
    unittest.main()
