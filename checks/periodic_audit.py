"""Regression and finite certificates for the independent periodic audit."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
from math import comb
from random import Random
import unittest


path=Path(__file__).resolve().parents[1]/'research'/'periodic_audit.py'
s=spec_from_file_location("periodic_audit_core",path)
pa=module_from_spec(s)
s.loader.exec_module(pa)


def defect_rows(n,E):
    """Direct coordinate rows of D_e, without row-space reduction."""
    for i,j,h in E:
        for k in range(3):
            row=Counter()
            row[6*i+k]-=1
            row[6*j+k]+=1
            yield dict(row),[0]*6
            row=Counter()
            row[6*i+k+3]-=1
            row[6*j+k+3]+=1
            row[6*j+(k+2)%3]+=h[(k+1)%3]
            row[6*j+(k+1)%3]-=h[(k+2)%3]
            u=tuple(int(k==t) for t in range(3))
            yield dict(row),pa.sym(u,h)


class PeriodicAudit(unittest.TestCase):
    def test_chemical_counts(self):
        for g,E in (pa.small_pair(),pa.exchange50(),pa.molecular_pair(pa.CONE),
                    pa.molecular_pair(pa.BASIS)):
            pa.verify_ge(g,E)
            n,arcs=pa.atom_edges(g,E)
            self.assertEqual(n,5*g)
            pairs=[(min(a,b),max(a,b)) for a,b,h in arcs]
            self.assertEqual(len(pairs),len(set(pairs)))
            d=Counter(i for e in pairs for i in e)
            self.assertEqual([d[i] for i in range(n)],[4]*g+[2]*(n-g))
            chart=Counter(l for a,b,h,l in E)
            self.assertEqual(chart,{1:6,2:13,8:1} if n==50 else {1:7,2:61,3:1,8:1})

    def test_finite_core_certificates(self):
        g,E=pa.small_pair()
        pa.rigid_core(5,[(a,b,l) for a,b,h,l in E if h==pa.O and max(a,b)<5])
        for n,arms in pa.core_types():
            pa.rigid_core(n,arms)
        self.assertEqual(len(list(pa.partitions(5))),52)
        self.assertEqual(len(list(pa.partitions(6))),203)

    def test_changed_lengths_only(self):
        g,E=pa.small_pair()
        _,F=pa.exchange50()
        self.assertEqual([e[:3] for e in E],[e[:3] for e in F])
        self.assertEqual([(a[3],b[3]) for a,b in zip(E,F) if a!=b],[(2,8),(8,2)])
        self.assertEqual([(a,b,h) for a,b,h,l in E if l==8],[(2,7,pa.O)])

    def test_three_reconnections_at_fixed_sites(self):
        n,old,new=pa.same_sites50()
        self.assertEqual(n,50)
        self.assertEqual(len(set(new)-set(old)),3)
        self.assertEqual(len(set(old)-set(new)),3)
        # The label permutation from a newly enumerated Q50 to the P50 sites.
        labels=[*range(15),*range(44,50),*range(15,44)]
        self.assertEqual(sorted(labels),list(range(50)))
        _,Q=pa.atom_edges(*pa.exchange50())
        self.assertEqual({(labels[a],labels[b],h) for a,b,h in Q},set(new))
        for seed,p in ((172452,1000003),(347512,1000033)):
            self.assertEqual(pa.xyz_cert(10,None,seed,p,(n,old)),(50,160,144,149,0,1))
            self.assertEqual(pa.xyz_cert(10,None,seed,p,(n,new)),(50,160,144,150,1,1))

    def test_all_chemical_subgraphs(self):
        g,E=pa.molecular_pair(pa.CONE)
        _,F=pa.molecular_pair(pa.BASIS)
        self.assertEqual([(a,b,l) for a,b,h,l in E],[(a,b,l) for a,b,h,l in F])
        self.assertEqual(sum(v!=w for v,w in zip(E,F)),2)
        for H in (E,F):
            count=Counter(sum(H[i][2]!=pa.O for i in s) for s in pa.simple_cycles(g,H))
            self.assertEqual(count,{0:121,1:84})
        for V in (pa.CONE,pa.BASIS):
            self.assertEqual(min(abs(pa.det(list(v))) for v in combinations(V,3)),1)
            for k in range(7):
                for subset in combinations(V,k):
                    self.assertEqual(len(pa.compress_dirs(subset)),min(k,3))

    def test_conic_and_full_rank(self):
        self.assertEqual(pa.symmetric_dim([[h] for h in pa.CONE]),5)
        self.assertEqual(pa.symmetric_dim([[h] for h in pa.BASIS]),6)
        self.assertEqual(pa.det([pa.sym(h,h) for h in pa.BASIS]),160)
        for x,y,z in pa.CONE:
            self.assertEqual(x*x-y*y+z*z+x*z,0)
        for h in pa.CONE:
            self.assertEqual(pa.symmetric_dim([[k] for k in pa.CONE if k!=h]),5)

    def test_atom_ranks_for_two_coordinate_sets(self):
        for seed,p in ((172452,1000003),(347512,1000033)):
            self.assertFalse(any(p%j==0 for j in range(2,1001)))
            args=dict(seed=seed,p=p)
            self.assertEqual(pa.xyz_cert(*pa.small_pair(),**args),(50,160,144,149,0,1))
            self.assertEqual(pa.xyz_cert(*pa.exchange50(),**args),(50,160,144,150,1,1))
            self.assertEqual(pa.xyz_cert(*pa.molecular_pair(pa.CONE),**args),
                             (175,560,519,524,1,0))
            self.assertEqual(pa.xyz_cert(*pa.molecular_pair(pa.BASIS),**args),
                             (175,560,519,525,1,1))

    def test_bst_all_subsets(self):
        E=pa.plane_bars()
        self.assertEqual(pa.orbit_bounds(E[:12]),(6,11,12))
        self.assertEqual(pa.orbit_bounds(E),(9,15,15))
        self.assertEqual(pa.all_bar_deficits(),(6,1,0))

    def test_full_edge_spaces_and_gauge_invariance(self):
        rng=Random(318402)
        for n in (2,4,8):
            def vec():
                return tuple(rng.randint(-3,3) for j in range(3))
            for _ in range(60):
                E=[(rng.randrange(n),rng.randrange(n),vec()) for i in range(rng.randint(1,2*n))]
                h=[vec() for i in range(n)]
                F=[(i,j,pa.add(t,pa.diff(h[i],h[j]))) for i,j,t in E]
                fixed,joint,loose=pa.orbit_bounds(E)
                self.assertEqual(pa.orbit_bounds(F),(fixed,joint,loose))
                self.assertLessEqual(joint,loose)
                D=list(defect_rows(n,E))
                self.assertEqual(pa.rank(r for r,z in D),fixed)
                self.assertEqual(pa.rank({**r,**{6*n+k:x for k,x in enumerate(z)}}
                                         for r,z in D),joint)

    def test_molecular_exterior_spans(self):
        for l in range(1,5):
            f=pa.exterior_rows(l,True)
            s=pa.exterior_rows(l,False)
            for k in range(1,6-l):
                self.assertEqual(f[k],comb(6,k))
                if k<=2:
                    self.assertEqual(s[k],comb(6,k))


if __name__=="__main__":
    unittest.main()
