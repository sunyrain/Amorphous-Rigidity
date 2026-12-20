"""Rational finite tests for MISMATCH.md.

The weighted length row is l times its actual derivative.  Each angle
row is |u| |v| times D cos(angle). These are admissible positive local
weights for checking the rank and orthogonal projection statements.
"""
from fractions import Fraction as Q
from functools import lru_cache
import itertools as it
import random
import unittest
try:
    from .selenium import Molecule, diff, det
    from .chain_energy import add, mul, trans, mv, mm, rank, nullspace, solve
    from .chain_observables import cross, dot
    from .acoustic import proj, matrix
except ImportError:
    from selenium import Molecule, diff, det
    from chain_energy import add, mul, trans, mv, mm, rank, nullspace, solve
    from chain_observables import cross, dot
    from acoustic import proj, matrix


def rows_at(ps, adj):
    bars = [(i, j) for i, near in enumerate(adj) for j in sorted(near) if i < j]
    D = matrix(ps, bars)
    blocks = []
    for i, near in enumerate(adj):
        first = len(D)
        for j, k in it.combinations(sorted(near), 2):
            u, v = diff(ps[j], ps[i]), diff(ps[k], ps[i])
            ju = diff(v, mul(Q(dot(u,v), dot(u,u)), u))
            kv = diff(u, mul(Q(dot(u,v), dot(v,v)), v))
            entry = [(0,0,0) for _ in ps]
            entry[i], entry[j], entry[k] = mul(-1,add(ju,kv)), ju, kv
            D.append(sum(entry, ()))
        blocks.append((first,len(D)))
    return D, len(bars), blocks


@lru_cache(maxsize=None)
def sample(lengths):
    model = Molecule()
    model.ng = 2
    model.chains = [(0, 1, length) for length in lengths]
    adj = model.neighbors()
    rng = random.Random(91733)
    ps = [tuple(rng.randrange(-6,7) for _ in range(3)) for _ in adj]
    D, l, blocks = rows_at(ps, adj)
    redundant = []
    for a,b in blocks[:2]:
        v, = nullspace(trans(D[a:b]))
        redundant.append([0]*a+v+[0]*(len(D)-b))
    basis = nullspace(trans(D)+redundant)
    return ps, D, l, redundant, basis


def trace_on_cols(space, cols):
    if not space:
        return Q(0)
    G = mm(space, trans(space))
    take = [[v[j] for j in cols] for v in space]
    part = mm(take, trans(take))
    return sum(solve(G, col)[i] for i,col in enumerate(trans(part)))


class MismatchTests(unittest.TestCase):
    def test_raw_and_reduced_dimensions(self):
        for lengths in ((1,1,2,3), (2,3,3,4), (3,3,4,4), (1,1,1,1)):
            ps, D, l, redundant, S = sample(lengths)
            self.assertEqual(rank(D), 3*len(ps)-6)
            self.assertEqual(len(D), 16+2*sum(lengths))
            self.assertEqual(len(S), 16-len(ps))
            self.assertEqual(len(redundant),2)
            for w in S+redundant:
                self.assertFalse(any(mv(trans(D),w)))
            for v,w in it.product(S, redundant):
                self.assertEqual(dot(v,w),0)
            self.assertEqual(rank(D[:l]), l)

    def test_angular_and_length_channels(self):
        for lengths in ((1,1,2,3), (2,3,3,4)):
            _, D, l, _, S = sample(lengths)
            self.assertEqual(rank([z[:l] for z in S]), len(S))
            self.assertEqual(rank([z[l:] for z in S]), len(S))
            K = trace_on_cols(S,range(l))
            A = trace_on_cols(S,range(l,len(D)))
            self.assertGreater(K, 0)
            self.assertGreater(A, 0)
            self.assertEqual(K+A, len(S))

    def test_parallel_bridge_counterexample(self):
        # Four 1-Se bridges on one Ge pair violate the independence hypothesis.
        ps, _, l, _, S = sample((1,1,1,1))
        self.assertEqual(rank([z[l:] for z in S]),len(S))
        end = diff(ps[1],ps[0])
        arms = [diff(x,ps[0]) for x in ps[2:]]
        normal = [cross(a,end) for a in arms]
        self.assertEqual(rank(normal),2)
        # The second hinge is measured from the translated origin at Se.
        # m_i dot end = -t_i |p_i x end|^2 supplies a third condition.
        augmented = [n+(dot(n,n),) for n in normal]
        self.assertEqual(rank(augmented),3)
        for p,n in zip(arms,normal):
            self.assertEqual(dot(cross(p,n),diff(end,p)), -dot(n,n))
        via_wrenches = (4-rank(augmented))+(4-rank(normal))
        self.assertEqual(via_wrenches,3)
        self.assertEqual(len(S)-rank([z[:l] for z in S]),via_wrenches)

    def test_affine_and_correlated_preferences(self):
        ps, D, l, _, S = sample((1,1,2,3))
        dilate = mv(D, sum(ps, ()))
        self.assertFalse(any(dilate[l:]))
        self.assertTrue(all(r > 0 for r in dilate[:l]))
        self.assertFalse(any(mv(S,dilate)))
        # A single perfectly aligned source produces a nonzero self stress.
        self.assertEqual(list(proj(S, S[0])), list(S[0]))
        self.assertFalse(any(proj(S, dilate)))

    def test_white_sources_exact_covariance(self):
        # Hadamard rows followed by local compatible projection give the
        # covariance without any stochastic sampling error.
        _, D, _, R, S = sample((2,3,3,4))
        size = 1
        while size <= len(D):
            size *= 2
        energy = Q(0)
        for k in range(size):
            white = [(-1)**bin((j+1)&k).count('1') for j in range(len(D))]
            compatible = diff(white, proj(R,white))
            self.assertFalse(any(mv(R,compatible)))
            residual = proj(S, compatible)
            energy += dot(residual,residual)
        self.assertEqual(energy/size,len(S))

    def test_clamping_only_increases_trace_by_removed_rank(self):
        _, D, _, R, S = sample((2,3,3,4))
        for removed in range(0,len(D[0]),7):
            clamp = nullspace(trans(D)[removed:]+R)
            self.assertTrue(0 <= len(clamp)-len(S) <= removed)
            self.assertEqual(rank(clamp+S),len(clamp))

    def test_nonlinear_squared_distance_relation(self):
        # Five points in three dimensions give one independent relation, even
        # if the embedding moves to an entirely different neighborhood.
        pts = [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,3,4)]
        bars = list(it.combinations(range(5),2))
        D = matrix(pts,bars)
        self.assertEqual(rank(D),9)
        def cm(ps):
            C = [[0]+[1]*5]
            for p in ps:
                C.append([1]+[dot(diff(p,q), diff(p,q)) for q in ps])
            return C
        A = cm(pts)
        self.assertEqual(det(A),0)
        gradient = []
        for i,j in bars:
            # Same variable in two symmetric positions. Difference quotient
            # is exact for polynomials of degree at most two in this variable.
            B, C = [r[:] for r in A], [r[:] for r in A]
            for p,q in ((i+1,j+1),(j+1,i+1)):
                B[p][q] += 1
                C[p][q] -= 1
            gradient.append(Q(det(B)-det(C),2))
        self.assertTrue(any(gradient))
        self.assertFalse(any(mv(trans(D),gradient)))
        v = [(1,1,0),(0,1,1),(-1,3,1),(4,3,2),(3,0,1)]
        for eps in (1,2,5):
            moved = [add(p,mul(eps,u)) for p,u in zip(pts,v)]
            self.assertEqual(det(cm(moved)),0)
            actual = [dot(diff(moved[i],moved[j]),diff(moved[i],moved[j]))-A[i+1][j+1]
                      for i,j in bars]
            error2 = [dot(diff(v[i],v[j]),diff(v[i],v[j])) for i,j in bars]
            self.assertEqual(dot(gradient,actual), eps**2*dot(gradient,error2))


if __name__ == "__main__":
    unittest.main()
