"""Exact NNN checks and independent expansion of the diamond certificates."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_evidence as ce


class Chemistry(unittest.TestCase):
    def test_complete_polytope(self):
        vertices = ce.vertices()
        self.assertEqual(len(vertices),14)
        self.assertEqual(vertices,set(map(ce.template,ce.CERTS)))
        # All allowed Ge stars, even if their other endpoints cannot coexist.
        # The inequality for partly defective K can be checked before averaging.
        links = [(i,j) for i,j in product(range(3),repeat=2) if i+j]
        for star in combinations_with_replacement(links,4):
            short = sum(i+j == 1 for i,j in star)
            k = sum(i for i,j in star)
            zeros = star.count((0,1))
            self.assertLessEqual(zeros,min(short,4-short)+max(4-k,0))

    def test_periodic_lifts(self):
        # Each cell has an A and a B atom. Use an honest 3D torus,
        # where distinct directions never identify two Ge partners.
        for cert in ce.CERTS:
            shifts,a,b = cert
            a,b = a.split(),b.split()
            n = len(a)
            L = 3*n
            directions = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
            def color(z):
                return sum(int(v)*w for v,w in zip(shifts[1:],z))%n
            lengths = Counter()
            stars = Counter()
            for z in product(range(L),repeat=3):
                for d,v in enumerate(directions):
                    u = tuple((i-j)%L for i,j in zip(z,v))
                    t = int(a[color(z)][d])+int(b[color(u)][d])
                    lengths[t] += 1
                    stars['A',z] += int(t==1)
                    stars['B',u] += int(t==1)
            self.assertEqual(sum(lengths.values()),4*L**3)
            self.assertEqual(len(stars),2*L**3)
            p = {i:F(v,4*L**3) for i,v in lengths.items()}
            h = tuple(F(j,2*L**3) for j in
                      (Counter(stars.values())[i] for i in range(5)))
            A,B,C,extra = ce.nnn(p)
            self.assertEqual(extra,0)
            self.assertTrue(ce.closed_c4(A,B,C,h))
            y = ce.template(cert)
            self.assertEqual((8*(B+C),8*C),y[:2])
            self.assertEqual(h,ce.margins(y)[:5])

    def test_c1_stars(self):
        types = [s for s in combinations_with_replacement(range(1,6),4)
                 if sum(s)==8]
        self.assertEqual(len(types),5)
        for config in combinations_with_replacement(range(5),5):
            z = [F(config.count(i),5) for i in range(5)]
            p = {i:sum(t*s.count(i)/4 for s,t in zip(types,z))
                 for i in range(1,6)}
            A,B,C,extra = ce.nnn(p)
            self.assertEqual(extra,0)
            self.assertEqual(ce.c1stars(A,B,C,z[2]),tuple(z))
            self.assertTrue(ce.c1local(A,B,C))
            self.assertLessEqual(A+B+C-F(1,4), A)
            self.assertLessEqual(A,(A+B+C)/3)
            self.assertLessEqual(z[0]-(8*(A+B+C)-2),2*p[2])
        q = F(347,1000)
        A,B,C = F(97,1000),F(194,1000),F(56,1000)
        self.assertEqual(ce.c1stars(A,B,C,F(224,1000)),
                         (8*q-2,0,3-8*q,0,0))

    def test_five_se_is_a_bound_not_an_exact_six_se_count(self):
        a = {1:F(1,2),2:F(1,4),3:F(1,8),5:F(1,8)}
        b = {1:F(1,2),2:F(1,4),3:F(1,8),4:F(1,16),6:F(1,16)}
        self.assertEqual(ce.nnn(a)[:3],ce.nnn(b)[:3])
        self.assertEqual(ce.nnn(a)[-1],0)
        self.assertEqual(ce.nnn(b)[-1],F(1,32))
        for j in range(2,12):
            p = {1:F(j-2,j-1),j:F(1,j-1)}
            A,B,C,u = ce.nnn(p)
            self.assertLessEqual(max(0,A-B/2),u)
            self.assertLessEqual(u,A)

    def test_nmr(self):
        q = F(292,1000)
        A,B,C = ce.geometric(q)
        self.assertEqual(A+B+C,q)
        self.assertEqual(A-B/2,F(28648704,10**9))
        self.assertEqual((A-B/2)*2/(3*q),F(65408,10**6))
        self.assertEqual(list(ce.nmr_budgets()),[
            ('C1',F(3,8),F(9,200),F(35,29),F(11,200)),
            ('C4',F(1,3),F(13,150),F(42,29),F(29,300)),
        ])

    def test_atomic_bounds(self):
        out = ce.rmc()
        self.assertEqual(out[310][:4],(3954,(624,565,491,7),151,12))
        self.assertEqual(out[310][-1],dict(short4=F(981,2),short5=583,
            paired5=F(983,2),count4=F(389,2),count5=F(257,2)))
        self.assertEqual(ce.long_bonds(F(292,1000),12,out[310][-1]),
                         (F(2011,30),F(2103,20)))
        self.assertEqual(ce.long_bonds(F(347,1000),12,out[310][-1]),
                         (F(3311,20),None))
        s = json.loads(ce.WITNESSES.read_text())['310']['short4']
        self.assertTrue(s)
        with self.assertRaises(AssertionError):
            ce.verify_cover({(601,602,603):1},{})

    def test_paired_chain_filter(self):
        # Enumerate from the two Ge ends and match bridge arms explicitly.
        # This bypasses the Hall inequalities and all Se-only DFS routines.
        edges = ce.candidates(ce.coordinates(),ce.BOXES[0],3200000)
        net = [set() for _ in range(3000)]
        for i,j in edges:
            net[i].add(j)
            net[j].add(i)
        def triple(v,used):
            choices = [(s,u) for s in net[v]-used if s>=600
                       for u in net[s] if u<600 and u!=v]
            return any(len({a,c,e})==len({b,d,f})==3
                       for (a,b),(c,d),(e,f) in product(choices,repeat=3))
        paths,_,count = ce.chains(edges)
        ok = set()
        hosts = set()
        partial = [(v,) for v in range(600)]
        for _ in range(5):
            partial = [p+(s,) for p in partial for s in net[p[-1]]
                       if s>=600 and s not in p]
        for p in partial:
            a = p[0]
            for b in net[p[-1]]:
                if a<b<600 and triple(a,set(p[1:])) and triple(b,set(p[1:])):
                    ok.add(tuple(sorted(p[1:])))
                    hosts.update((a,b))
        self.assertEqual((len(ok),len(hosts)),(20,34))
        self.assertEqual((ok,len(hosts)),(paths['paired'],count))


if __name__ == '__main__':
    unittest.main()
