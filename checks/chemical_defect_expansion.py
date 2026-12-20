"""Rank witnesses for the defect expansion, using actual hinge axes.

This is a check of finite algebra. It neither tests a particular chemical
geometry nor substitutes a sample rank for the infinite-volume estimates.
Only the standard library and the lattice cell constructor are needed.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb
from pathlib import Path
from random import Random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research.chemical_stability_cut import cluster, neighbors

P = 1000003


def axis(a, b):
    return tuple((b[i]-a[i]) % P for i in range(3)) + tuple(
        (a[i-2]*b[i-1] - a[i-1]*b[i-2]) % P for i in range(3))


def endpoint_rows(chain):
    """Basis of all covectors annihilating the successive Pluecker axes."""
    original = [axis(a,b) for a,b in zip(chain,chain[1:])]
    g = [list(row) for row in original]
    piv = []
    for j in range(6):
        u = len(piv)
        k = next((k for k in range(u,len(g)) if g[k][j]), None)
        if k is None:
            continue
        piv.append(j)
        g[k],g[u] = g[u],g[k]
        fac = pow(g[u][j],-1,P)
        g[u] = [(v*fac)%P for v in g[u]]
        for i in range(len(g)):
            if i!=u and g[i][j]:
                fac = g[i][j]
                g[i] = [(v-fac*w)%P for v,w in zip(g[i],g[u])]
    assert len(piv)==len(original)
    for j in range(6):
        if j in piv:
            continue
        row = [int(i==j) for i in range(6)]
        for i,k in enumerate(piv):
            row[k] = -g[i][j] % P
        assert all(sum(a*b for a,b in zip(row,r))%P==0 for r in original)
        yield row


def sparse_echelon(rows):
    """Column buckets, no numerical pivot tolerance."""
    by_col = {}
    for row in rows:
        if row:
            by_col.setdefault(min(row),[]).append(row)
    piv = {}
    while by_col:
        i = min(by_col)
        bucket = by_col.pop(i)
        v = min(bucket,key=len)
        inv = pow(v[i],-1,P)
        pv = {j:x*inv%P for j,x in v.items()}
        piv[i] = pv
        for u in bucket:
            if u is v:
                continue
            x = u[i]
            for j,f in pv.items():
                y = (u.get(j,0)-x*f)%P
                if y:
                    u[j]=y
                else:
                    u.pop(j,None)
            if u:
                by_col.setdefault(min(u),[]).append(u)
    return piv


def witness(vertices, weights, seed, order=None):
    """One Ge coordinate per vertex, also shared across its exterior chains."""
    rng = Random(seed)
    def position():
        return tuple(rng.randrange(-21011,21012) for _ in range(3))
    endpoints = {x for edge in weights for x in edge}
    pos = {v:position() for v in sorted(endpoints)}
    num = {v:i for i,v in enumerate(sorted(vertices,key=order))}
    equations = []
    for (a,b),w in sorted(weights.items()):
        chain = [pos[a]]+[position() for _ in range(5-w)]+[pos[b]]
        for f in endpoint_rows(chain):
            row = {6*num[v]+j:(s*c)%P for v,s in ((a,+1),(b,-1)) if v in num
                   for j,c in enumerate(f) if c}
            equations.append(row)
    assert len(equations)==sum(weights.values())
    piv = sparse_echelon(equations)
    cols = 6*len(vertices)
    free = set(range(cols))-piv.keys()
    active = set()
    if len(free)==1:
        vector = {free.pop():1}
        for i,g in reversed(tuple(piv.items())):
            vector[i] = -sum(x*vector[j] for j,x in g.items() if j!=i)%P
        assert all(sum(x*vector[j] for j,x in g.items())%P==0 for g in piv.values())
        active = {v for v,i in num.items() if any(vector[6*i+j] for j in range(6))}
    return len(equations),len(piv),cols-len(piv),active


def layered(args):
    v = cluster(*args)
    weights = {tuple(sorted((a,b))):(1,2,4,4)[i] for a in v
               for i,b in enumerate(neighbors(a))}
    return v, weights


def alternatives():
    """Diamond marking on the two layers of Z^4 with sums 0 and 1."""
    import itertools
    def adj(x):
        d = 1-2*sum(x)
        for i in range(4):
            yield tuple(t+d*(i==j) for j,t in enumerate(x))
    minus = {tuple(2*(j==0)-b for j,b in enumerate(x))
             for x in itertools.product(range(2),repeat=4) if sum(x) in (1,2)}
    plus = {tuple(b-3*(j==0) for j,b in enumerate(x))
            for x in itertools.product(range(3),repeat=4) if sum(x) in (3,4)}
    touched = sorted({tuple(sorted((v,u))) for v in minus for u in adj(v)})
    inside = sorted({tuple(sorted((v,u))) for v in plus for u in adj(v) if u in plus})
    assert (len(minus),len(touched),len(plus),len(inside))==(10,28,35,52)
    return minus,touched,plus,inside


class Expansion(unittest.TestCase):
    def test_248_and_255_actual_chain_rows(self):
        for args,target in [((3,18,6,6),(2244,2244,0)),
                            ((4,19,7,3),(2471,2471,1))]:
            v,w = layered(args)
            self.assertEqual(len({x[1:] for x in v}),(248 if target[-1]==0 else 255))
            nr,r,dim,active = witness(v,w,41255,lambda a:(a[2],a[1],a[3],a[0]))
            self.assertEqual((nr,r,dim),target)
            if dim:
                self.assertTrue(active)
                # Every marked edge must touch the nonzero support.
                self.assertEqual({x[1:] for x in active},{x[1:] for x in v})

    def test_nonzero_units_in_each_of_34_minimal_sets(self):
        from research import chemical_stability_motifs as mot
        total=Counter()
        enumerated=Counter()
        for marks,sets in mot.catalogue().items():
            small = frozenset.intersection(*sets)
            large = frozenset.union(*sets)
            self.assertIn(small,sets)
            self.assertIn(large,sets)
            self.assertEqual({v[1:] for v in small},marks)
            w = {tuple(sorted((a,b))):(1,2,4,4)[i]
                 for a in large for i,b in enumerate(neighbors(a))}
            nr,r,f,act = witness(large,w,41255,lambda a:(a[2],a[1],a[3],a[0]))
            self.assertEqual((nr,r,f),(6*len(large)-1,6*len(large)-1,1))
            self.assertEqual(act,small)
            total[mot.width(marks)] += len(small)
            enumerated[len(small)] += 1
        self.assertEqual(enumerated,{410:10,411:20,412:4})
        self.assertEqual(total,{10:4112,11:4522,12:4924,13:410})
        self.assertEqual(sum((266-j)*c for j,c in total.items()),3560208)

    def test_short_and_long_diamond(self):
        v,e,u,g = alternatives()
        for k in (24,25):
            w = {edge:3-int(j<k) for j,edge in enumerate(e)}
            self.assertEqual(witness(v,w,8710)[:3],(84-k,84-k,k-24))
        for k in (48,49):
            w = {edge:3+int(j<k) for j,edge in enumerate(g)}
            self.assertEqual(witness(u,w,8735)[:3],(156+k,204,6))

    def test_scaling_and_chemical_conversion(self):
        self.assertTrue(all(P%i for i in range(2,1001)))
        for r in (25,255,1031):
            m=3*r+2
            self.assertEqual(m+1,3*(r+1))
            self.assertGreaterEqual(2*r-1,r+1)
        N = lambda j:265-j+1
        K = 10*N(10)+11*N(11)+12*N(12)+N(13)
        self.assertEqual(K,8666)
        for xi in (-50,0,50):
            D = 7500+xi
            for mu in (F(-1,59),F(0),F(1,59)):
                self.assertEqual(F(1500,D-265*mu)-F(1500,D),
                                 F(1500*265*mu,D*(D-265*mu)))
            derivative = F(1500*265,D**2)
            self.assertEqual(derivative*F(-K,265),F(-1500*K,D**2))
        self.assertEqual(F(1500*K,7500**2),F(4333,18750))
        self.assertEqual(2*comb(28,25),6552)
        self.assertEqual(2*comb(52,49),44200)


if __name__ == '__main__':
    unittest.main()
