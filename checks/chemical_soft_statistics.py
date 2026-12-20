"""Small, exact checks for CHEMICAL_SOFT_STATISTICS.md."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import comb, factorial
from collections import Counter
import unittest


def rank2(weights):
    """External redundancy on two vertices with two parallel chains."""
    return max(sum(weights)-6,0)


def toy_redundancy(trits):
    # Two independent two-vertex subsystems.
    return rank2([3+t for t in trits[:2]])+rank2([3+t for t in trits[2:]])


def det3(m):
    x,y,z = m
    return (x[0]*(y[1]*z[2]-y[2]*z[1])
            -x[1]*(y[0]*z[2]-y[2]*z[0])
            +x[2]*(y[0]*z[1]-y[1]*z[0]))


def observed_value(faces):
    # Bounded-range response, including a two-opposite-face correction.
    out = 3
    for j in range(6):
        out += max(2-faces.get(j,10),0)
    out += int(faces.get(0,10)<=1 and faces.get(2,10)<=1)
    out += 3*int(all(faces.get(j,10)==0 for j in (0,2,5)))
    out += 7*int(faces.get(1,10)<=1 and faces.get(0,10)<=1)
    return out


def increment(indices, levels):
    ans = 0
    for mask in product((0,1),repeat=len(indices)):
        fs = {i:l for i,l,b in zip(indices,levels,mask) if b}
        ans += (-1)**(len(indices)-sum(mask))*observed_value(fs)
    return ans


class SoftStats(unittest.TestCase):
    def test_fixed_counts_and_placement_variance(self):
        vals = [toy_redundancy(t) for t in set(permutations((-1,0,0,1)))]
        self.assertEqual(len(vals),12)
        self.assertTrue(min(vals)<max(vals))
        self.assertEqual(sum(vals),8)
        for n in range(1,7):
            # independent copies with exactly one + and one - per four sites
            # give additive conditional variance under this stricter quotient.
            hist = {0:1}
            for _ in range(n):
                new = {}
                for u,mult in hist.items():
                    for v in vals:
                        new[u+v] = new.get(u+v,0)+mult
                hist = new
            var = sum(F(w,12**n)*(v-F(2*n,3))**2 for v,w in hist.items())
            self.assertEqual(var,F(2*n,9))

    def test_lattice_basis_and_mixed_differences(self):
        for extra in [(1,0,-1),(1,1,0)]:
            basis = ((0,0,-1),(0,1,0),extra)
            self.assertEqual(abs(det3(basis)),1)
            for n in (3,5,8):
                dual_zeros = [a for a in product(range(n),repeat=3)
                              if all(sum(x*y for x,y in zip(a,v))%n==0 for v in basis)]
                self.assertEqual(dual_zeros,[(0,0,0)])
        self.assertGreater(rank2([4,4])-rank2([4,2])-rank2([2,4])+rank2([2,2]),0)
        for a,b in product(range(2,5),repeat=2):
            self.assertGreaterEqual(rank2([a+1,b+1])-rank2([a+1,b])
                                    -rank2([a,b+1])+rank2([a,b]),0)

    def test_six_faces(self):
        for n in range(1,10):
            actual = 0
            for z in product(range(n),repeat=3):
                faces = {2*i+s:(z[i] if s==0 else n-z[i]-1)
                         for i,s in product(range(3),(0,1))}
                actual += observed_value(faces)
            asymptotic = 0
            for k in range(4):
                for indices in combinations(range(6),k):
                    if len({i//2 for i in indices})!=k:
                        continue
                    asymptotic += n**(3-k)*sum(increment(indices,levels)
                                              for levels in product(range(2),repeat=k))
            self.assertEqual(asymptotic,3*n**3+18*n**2+4*n+3)
            if n>=4:
                self.assertEqual(actual,asymptotic)

    def test_complex_weight(self):
        for p in [(0.2,0.3,0.5),(0.1,0.1,0.8),(0.8,0.15,0.05)]:
            for a,b in product((.1j,.01-.2j,.005,-.01-.03j),repeat=2):
                shift = (a,b,-a-b)
                z = [x+y for x,y in zip(p,shift)]
                L = sum(map(abs,z))
                self.assertLessEqual(L*L,1+sum(abs(y)**2/x for x,y in zip(p,shift))+1e-12)
                q = [abs(x)/L for x in z]
                for n in range(1,7):
                    self.assertAlmostEqual(sum(abs(z[i])**n for i in range(3)),
                                           L**n*sum(y**n for y in q))

    def test_paired_words_and_orientation_rank(self):
        # A one-dimensional encoding stands for the list of cells. All
        # shifted reading windows of radius k around corresponding marked
        # sites must see identical reference data before the exchange.
        for k in range(5):
            unit = 2*k+3
            ring = 2*unit+1
            n_pairs = 6
            active = [2*i*ring+unit for i in range(n_pairs)]
            passive = [v+ring for v in active]
            reference = [0]*(2*ring*n_pairs)
            for v in active:
                reference[v-unit] = reference[v+unit] = 1
            for v in passive:
                reference[v-unit] = reference[v+unit] = -1
            words = None
            score = Counter()
            for mask in product((0,1),repeat=n_pairs):
                row = reference.copy()
                defect = 0
                for i,b in enumerate(mask):
                    row[active[i]] = b
                    row[passive[i]] = 1-b
                    # The active pair begins at capacity six. The other
                    # begins below six. Its extra unit is independent.
                    defect += rank2([3,3+b])+rank2([2,4-b])
                padded = [-9]*k+row+[-9]*k
                hist = Counter(tuple(padded[j:j+2*k+1]) for j in range(len(row)))
                if words is None:
                    words = hist
                self.assertEqual(hist,words)
                score[defect] += 1
            self.assertEqual(score,{j:comb(n_pairs,j) for j in range(n_pairs+1)})

    def test_exact_counts_mode(self):
        for m in range(3,14):
            for a in range(1,m-1):
                for b in range(1,m-a):
                    c = m-a-b
                    def prob(i,j,k):
                        return F(factorial(m)*a**i*b**j*c**k,
                                 factorial(i)*factorial(j)*factorial(k)*m**m)
                    mode = prob(a,b,c)
                    self.assertGreaterEqual(mode,F(1,(m+1)**2))
                    self.assertEqual(mode,max(prob(i,j,m-i-j) for i in range(m+1)
                                              for j in range(m-i+1)))

    def test_score_identity(self):
        # The exponential-family derivative of a finite expectation is Cov(K,P).
        p = (F(1,5),F(1,2),F(3,10))
        mass = mu = mu_k = derivative = joint = F(0)
        for t in product((-1,0,1),repeat=4):
            w = F(1)
            for v in t:
                w *= p[v+1]
            y = toy_redundancy(t)
            k = t.count(1)
            mass += w
            mu += w*y
            mu_k += w*k
            joint += w*k*y
            derivative += w*y*(k-4*p[2])
        self.assertEqual(mass,1)
        self.assertEqual(mu_k,4*p[2])
        self.assertEqual(derivative,joint-mu*mu_k)


if __name__=="__main__":
    unittest.main()
