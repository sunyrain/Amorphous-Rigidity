"""All 2- and 3-chain bundles, a shared Ge, and source count checks."""
import itertools as it
from fractions import Fraction as Q
import random
import unittest

try:
    from .selenium import Molecule, diff
    from .chain_energy import add,mul,trans,mv,mm,rank,nullspace
    from .chain_observables import dot
    from .mismatch import rows_at,trace_on_cols
    from .acoustic import proj
except ImportError:
    from selenium import Molecule, diff
    from chain_energy import add,mul,trans,mv,mm,rank,nullspace
    from chain_observables import dot
    from mismatch import rows_at,trace_on_cols
    from acoustic import proj
from research import ring_audit as audit


def molecule(groups):
    model = Molecule()
    model.ng = max(max(g) for g in groups)+1
    model.chains = [(i,j,k) for (i,j),lengths in groups.items() for k in lengths]
    adj = model.neighbors()
    rng = random.Random(741)
    ps = [tuple(rng.randrange(-13,14) for _ in range(3)) for _ in adj]
    D,nb,blocks = rows_at(ps,adj)
    return model,adj,ps,D,nb,blocks


def rows_for_group(adj,atoms):
    keep = set(atoms)
    edges = [(i,j) for i,row in enumerate(adj) for j in sorted(row) if j>i]
    ang = [(i,j,k) for i,row in enumerate(adj) for j,k in it.combinations(sorted(row),2)]
    return [j for j,e in enumerate(edges+ang) if set(e)<=keep]


class RingBudgetTests(unittest.TestCase):
    def test_all_two_end_sets(self):
        for m in [2,3]:
            for lengths in it.combinations_with_replacement(range(1,5),m):
                n4,n5 = [sum(a+b+2==k for a,b in it.combinations(lengths,2))
                          for k in (4,5)]
                d = max(sum(5-l for l in lengths)-6,0)
                self.assertGreaterEqual(d,2*n4+n5)
                _,_,_,D,_,_ = molecule({(0,1):lengths})
                self.assertEqual(len(D)-rank(D),d)
        # Four bridges use up both Ge and form a separate finite molecule.
        self.assertLess(4*4-6,2*6)

    def test_shared_ge_and_dilation(self):
        # One four- and one five-membered ring share the entire central Ge star.
        model,adj,ps,D,nb,blocks = molecule({(0,1):[1,1],(0,2):[1,2]})
        a,b = blocks[0]
        local, = nullspace(trans(D[a:b]))
        local = (0,)*a+tuple(local)+(0,)*(len(D)-b)
        reduced = nullspace(trans(D)+[local])
        self.assertEqual(len(reduced),3)
        g = mv(D,sum(ps,()))
        self.assertFalse(any(g[nb:]))
        columns,slabs = [],[]
        for group in [(0,1,3,4),(0,2,5,6,7)]:
            indices = rows_for_group(adj,group)
            embedded = []
            for eq in nullspace(trans([D[j] for j in indices])):
                w = [0]*len(D)
                for j,t in zip(indices,eq):
                    w[j] = t
                s = diff(w,proj([local],w))
                self.assertFalse(any(mv(trans(D),s)))
                self.assertEqual(dot(local,s),0)
                embedded.append(s)
            y = [v if j in indices else 0 for j,v in enumerate(g)]
            self.assertFalse(any(mv(reduced,y)))
            self.assertTrue(any(y))
            self.assertTrue(any(any(s[j]!=0 and j not in indices for j in range(a,b))
                                for s in embedded))
            columns.extend(embedded)
            slabs.append(embedded)
        self.assertEqual([len(xs) for xs in slabs],[2,1])
        self.assertTrue(any(dot(s,t)!=0 for s in slabs[0] for t in slabs[1]))
        self.assertEqual(rank(columns),3)
        self.assertEqual(rank(columns+reduced),3)

    def test_positive_remainder_and_trace(self):
        # A third side of the Ge triangle adds collective redundancies.
        _,adj,ps,D,nb,blocks = molecule({(0,1):[1,1],(0,2):[1,2],(1,2):[1,1]})
        L = []
        for a,b in blocks[:3]:
            loc, = nullspace(trans(D[a:b]))
            L.append([0]*a+loc+[0]*(len(D)-b))
        S = nullspace(trans(D)+L)
        self.assertEqual(len(S),11)
        g = mv(D,sum(ps,()))
        B,groups = [], []
        for atoms in [(0,1,3,4),(0,2,5,6,7),(1,2,8,9)]:
            indices = rows_for_group(adj,atoms)
            groups.append([j for j in indices if j<nb])
            for eq in nullspace(trans([D[j] for j in indices])):
                w = [0]*len(D)
                for j,t in zip(indices,eq):
                    w[j] = t
                B.append(diff(w,proj(L,w)))
        self.assertEqual(rank(B),5)
        rem = nullspace(trans(D)+L+B)
        self.assertEqual(len(rem),6)
        for indices in groups:
            y = [v if j in indices else 0 for j,v in enumerate(g)]
            self.assertFalse(any(mv(B,y)))
            zz = proj(S,y)
            self.assertEqual(zz,proj(rem,y))
            self.assertGreater(dot(zz,zz),0)
            self.assertLessEqual(dot(zz,zz)/dot(y,y),trace_on_cols(rem,indices))

    def test_vector_digitization(self):
        self.assertEqual(audit.read_counts("GeSe4"),(10,14,6,6,3,1,3,0,0))
        self.assertEqual(audit.read_counts("GeSe3"),(16,21,16,9,3,4,1,0,0))
        for name in audit.CASES:
            for y in audit.scaled(name):
                self.assertLess(abs(y-round(y)),Q(1,2000))
        self.assertEqual(audit.lower(80,400,10,14),Q(17,200))
        self.assertEqual(audit.lower(80,400,10,14,8),Q(27,200))
        self.assertEqual(audit.lower(80,400,10,14,8,4),Q(1,8))

    def test_layer_bound(self):
        for l,V,z in it.product([1,6],[.2,2,15],[.01,.3,1,2]):
            # Test a staircase cumulative distribution N(w)=floor(10 w^3)/10.
            b = 0
            for i in range(1,1200):
                t = i/1200
                w = z*((1-t)/t)**.5
                b += min(l,V*int(10*w**3)/10)/1200
            self.assertLessEqual(b,3*l**(1/3)*V**(2/3)*z**2)


if __name__ == '__main__':
    unittest.main()
