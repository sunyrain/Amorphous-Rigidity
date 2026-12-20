"""Tests for finite-period skeletons, density accounting and the moment filter."""
from collections import deque
from fractions import Fraction as Q
import itertools as it
import math
import unittest


def step(x, b, r=1):
    return tuple(xx+(r if j==b else 0) for j,xx in enumerate(x))


def grid(R):
    def mod(x):
        return tuple(t%R for t in x)
    paths, V, E = [], set(), set()
    directions = [(0,),(1,),(2,),(0,1),(0,2),(1,2)]
    for directions_used in directions:
        x = (0,0,0)
        seq = [x]
        for b in directions_used*R:
            V.add(mod(x))
            E.add((mod(x),b))
            x = step(x,b)
            seq.append(x)
        paths.append(seq)
    dist = dict.fromkeys(V,0)
    q = deque(V)
    while q:
        x = q.popleft()
        for j,r in it.product(range(3),(-1,1)):
            y = mod(step(x,j,r))
            if y not in dist:
                dist[y] = dist[x]+1
                q.append(y)
    roots, all_edges = {x:x for x in V}, set(E)
    for x in sorted(dist,key=dist.get):
        if x in V:
            continue
        for j,r in it.product(range(3),(-1,1)):
            y = step(x,j,r)
            if dist[mod(y)]<dist[x]:
                all_edges.add((x if r==1 else mod(y),j))
                roots[x] = tuple(u+v-w for u,v,w in zip(y,roots[mod(y)],mod(y)))
                break
    return paths,V,E,all_edges,roots


class RankLawTests(unittest.TestCase):
    def test_skeleton_density_and_root_translation_cost(self):
        for R in (3,4,5,6,9,14):
            paths,V,E,edges,roots = grid(R)
            self.assertEqual(len(roots),R**3)
            self.assertLessEqual(len(E),9*R)
            self.assertGreaterEqual(len(E),len(V))
            self.assertEqual(len(edges),R**3+len(E)-len(V))
            for path in paths:
                self.assertEqual(sum(path[-1]),len(path)-1)
                for i,x in enumerate(path):
                    self.assertLessEqual(sum((u-i*d/(len(path)-1))**2
                                             for u,d in zip(x,path[-1])),1)
            cost = 0
            for x,j in edges:
                y = step(x,j)
                ym = tuple(t%R for t in y)
                dy = tuple(u+v-w-r for u,v,w,r in zip(y,roots[ym],ym,roots[x]))
                cost += sum(a*a for a in dy)
                self.assertEqual(sum(abs(a) for a in dy),int((x,j) in E))
            self.assertEqual(cost,len(E))

    def test_paths_in_full_lift(self):
        for R in [3,4,5,6]:
            _,_,_,edges,_ = grid(R)
            def mod(x):
                return tuple(t%R for t in x)
            for x in it.product(range(R),repeat=3):
                targets = {step(x,i) for i in range(3)}
                frontier = deque([(x,0)])
                seen = {x}
                while frontier and targets:
                    y,t = frontier.popleft()
                    targets.discard(y)
                    if t>=16*R:
                        continue
                    for j,r in it.product(range(3),(-1,1)):
                        z = step(y,j,r)
                        if z in seen or (mod(z if r<0 else y),j) not in edges:
                            continue
                        frontier.append((z,t+1))
                        seen.add(z)
                self.assertFalse(targets)

    def test_endpoint_tables_and_exact_counts(self):
        for M in (8,12,16):
            for bits in it.product(range(2),repeat=M//2):
                for table in (1,2):
                    start = (3 if table==1 else 1)*M//4
                    contacts = [[],[]]
                    parity = 0
                    for i in range(2*M):
                        if table==1:
                            if i<3*M//4 or i>=5*M//4:
                                contacts[parity].append(i//M)
                        elif i<M//4 or i>=M:
                            contacts[parity].append(i//M)
                        elif i>=3*M//4:
                            contacts[parity^1].append(i//M)
                        if start<=i<start+len(bits):
                            parity ^= bits[i-start]
                    self.assertEqual(sum(map(len,contacts)),3*M//2)
                    self.assertEqual(sum(len(set(a))==2 for a in contacts),1-parity)
                    self.assertEqual(sum(not a for a in contacts),int(table==1)*(1-parity))
        for w in [0,1,50,10000]:
            e,h,a = 63+w,13,Q(87,2)
            n1,n2,n3 = 6*(e-h),6*(h+a),6*(e-a)
            g,N = 6*e,6*(5*e+h-a)
            self.assertEqual(g+n1+2*n2+3*n3,N)
            self.assertEqual(n1+n2+n3,2*g)
            self.assertGreater(Q(g,N),Q(1,5))
            if w==0:
                self.assertEqual(Q(g,N),Q(126,569))

    def test_fejer_degree_and_tail(self):
        # Evaluate the polynomial by Chebyshev recurrence and by the sine rule.
        for k in range(1,82):
            m = 1+(k-1)//4
            self.assertLessEqual(2*(2*m-2)+1,k)
            for i in range(1,101):
                y = i/100.
                a = 1-2*y
                c,d = 1.,a
                value = m
                for j in range(1,m):
                    value += 2*(m-j)*d
                    c,d = d,2*a*d-c
                p = (value/m**2)**2
                exact = (math.sin(m*math.asin(math.sqrt(y)))/(m*math.sqrt(y)))**4
                self.assertAlmostEqual(p,exact,places=12)
                self.assertLessEqual(p,min(1.,1/(m**4*y**2))+1e-12)
            # Exact integral of min(1,m^-4 w^-4) against d(w^3) on [0,1].
            bound = Q(1,m**3)+Q(3,m**4)*(m-1)
            self.assertLessEqual(bound,Q(4,m**3))

    def test_matching_moments_extreme_endpoint(self):
        # Gaussian-Jacobi toy comparison via a parity character on a 3D torus.
        # A shift by half a period in one axis leaves low moments of the cubic
        # Laplacian unchanged while eliminating its one zero mode.
        for n in (4,7,11):
            def moments(offset):
                ys = [sum(math.sin(math.pi*x/n)**2 for x in (a+offset,b,c))/3
                      for a,b,c in it.product(range(n), repeat=3)]
                return sum(y==0 for y in ys),[sum(y**j for y in ys)/n**3 for j in range(n+1)]
            f,A = moments(0)
            g,B = moments(.5)
            self.assertEqual((f,g),(1,0))
            for x,y in zip(A[:-1],B[:-1]):
                self.assertAlmostEqual(x,y,places=13)
            self.assertGreater(abs(A[-1]-B[-1]),1e-13)


if __name__ == '__main__':
    unittest.main()
