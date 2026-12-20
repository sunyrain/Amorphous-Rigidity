"""Checks for the layered counterexamples in CHEMICAL_MULTIPLE_TRANSITIONS.

Enumerate actual lifted incidence, including the interface-only nine-point
witnesses. Verify the finite restriction map of the low-side elimination
by rank equality with all externally specified columns removed.
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random
import unittest

try:
    from .chemical_double_transition import rank, partition_rank
except ImportError:
    from chemical_double_transition import rank, partition_rank


E = ((0,0,0),(1,0,0),(0,1,0),(0,0,1))
PAIRS = list(combinations(range(4), 2))


def add(z, y, sign=1):
    return tuple(x + sign * h for x,h in zip(z,y))


def offset(z, i, m, P):
    if z[2] % P < m:
        return 0
    return (0,0,z[0],z[0]+z[1])[i] % 2


def lift_cost(z, kind, m, P):
    """For each choice of corner sheets, match the potential middle neighbors."""
    best = 6
    count = 0
    for s in product((0,1),repeat=4):
        lost = 0
        for i,j in PAIRS:
            if kind==0:  # b corners, a middle
                middle=add(add(z,E[i]),E[j])
                a = s[i]^offset(middle,j,m,P)
                b = s[j]^offset(middle,i,m,P)
            else:  # a corners, b middle
                a = s[i]^offset(add(z,E[i],-1),j,m,P)
                b = s[j]^offset(add(z,E[j],-1),i,m,P)
            lost += (a!=b)
        if lost<best:
            best=lost
            count=1
        elif lost==best:
            count+=1
    if best<=1:
        assert count==2
    return best


class Multiple(unittest.TestCase):
    def test_all_interface_parities(self):
        table = {
            (0,0): ((4,0,0),(4,0,0)),
            (0,1): ((0,4,0),(2,2,0)),
            (1,0): ((0,4,0),(0,2,2)),
            (1,1): ((0,0,4),(0,0,4))}
        for kind, z3 in product((0,1), range(4)):
            pair = (int(z3>=2), int((z3+1-2*kind)%4>=2))
            counts = [0,0,0]
            for x,y in product((0,1),repeat=2):
                d = lift_cost((x,y,z3),kind,2,4)
                counts[min(d,2)] += 1
            self.assertEqual(tuple(counts),table[pair][kind])

    def test_coefficients_from_actual_incidence(self):
        self.assertEqual(comb(28,25),3276)
        self.assertEqual(comb(26,25),26)
        for P in (2,4,8):
            previous = -1
            for m in range(P):
                n10,n9 = 0,0
                for z in product(range(P),repeat=3):
                    for kind in (0,1):
                        cost=lift_cost(z,kind,m,P)
                        n10 += (cost==0)
                        n9 += (cost==1)
                if m:
                    self.assertEqual(2*n10, P**2*(4*m-3))
                    self.assertEqual(n9,3*P**2)
                else:
                    self.assertEqual((n10,n9),(0,0))
                beta=Fraction(2*(n10*comb(28,25)+n9*comb(26,25)),8*P**3)
                self.assertEqual(beta, Fraction(1638*m-1209,P) if m else 0)
                self.assertGreater(beta,previous)
                previous=beta

    def test_exact_low_layer_projection(self):
        def identify(rows,pins):
            return [(0 if i in pins else i,0 if j in pins else j,c)
                    for i,j,c in rows]
        rng = Random(4971)
        trials = nontrivial = 0
        body = set(range(8))
        for _ in range(128):
            rows=[(i,j,rng.randint(2,4)) for i,j in combinations(sorted(body),2)
                  if rng.random()<0.52]
            full = rank(rows)[0]
            for k in (1,2,3,4):
                t=set(range(k))
                z = t | set(rank(identify(rows,t))[1][0])
                r_visible=rank([e for e in rows if {e[0],e[1]}<=z])[0]
                r_after=rank(identify(rows,z))[0]
                self.assertEqual(full, r_visible+r_after)
                trials+=1
                if t<z<body:
                    nontrivial+=1
            partition_rank.cache_clear()
        self.assertEqual(trials,512)
        self.assertGreater(nontrivial,0)


if __name__ == "__main__":
    unittest.main()
