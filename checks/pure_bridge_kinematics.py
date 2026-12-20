"""Finite checks for PURE_BRIDGE_KINEMATICS.md. Standard library only."""
from itertools import combinations
import random
import unittest

P = 1009
E = [tuple(int(i==j) for i in range(4)) for j in range(4)]


def wedge(u,v):
    return tuple(u[i]*v[j]-u[j]*v[i] for i,j in combinations(range(4),2))


def rank(columns,p=P):
    pivots = {}
    for col in columns:
        v = {i:x%p for i,x in col.items() if x%p}
        while v:
            k = min(v)
            if k not in pivots:
                val = pow(v[k],-1,p)
                pivots[k] = {i:x*val%p for i,x in v.items()}
                break
            scale = v[k]
            for i,x in pivots[k].items():
                y = (v.get(i,0)-scale*x)%p
                if y:
                    v[i]=y
                else:
                    v.pop(i,None)
    return len(pivots)


def numerator(x,y,j):
    """A=E0, B=E1. Coordinates are c,alpha_123,beta_023."""
    c = int(j==0)
    a = -y[0]*c+(y[j] if 1<=j<=3 else 0)
    b = -x[1]*c+(x[[0,2,3][j-4]] if j>=4 else 0)
    return tuple(a*u+b*v+c*w for u,v,w in
                 zip(wedge(E[0],x),wedge(y,E[1]),wedge(y,x)))


def diamond():
    # Three actual diamond six-cycles sharing edge A0--B0.
    edges = set()
    t = [E[i][1:] for i in range(1,4)]
    a = (0,0,0)
    for i,j in [(0,1),(1,2),(2,0)]:
        b = t[i]
        c = tuple(x-y for x,y in zip(t[i],t[j]))
        d = tuple(-x for x in t[j])
        for z,w in [(a,a),(b,a),(b,c),(c,c),(c,d),(a,d)]:
            edges.add(((0,z),(1,w)))
    return sorted(edges)


def matrix(unselected=()):
    # Delete a reference vertex potential. Remaining columns give Im(gradient)
    # plus rotations permitted by unselected bridges, then direct hinge axes.
    edges = diamond()
    vertices = sorted(set(sum(edges,())))
    rng = random.Random(102)
    def pt():
        return (1,)+tuple(rng.randrange(51) for _ in range(3))
    q = {u:pt() for u in vertices}
    cols = []
    for u in vertices[1:]:
        for j in range(6):
            cols.append({6*i+j:(1 if b==u else -1) for i,(a,b) in
                         enumerate(edges) if u==a or u==b})
    append = lambda i,g:cols.append({6*i+j:x for j,x in enumerate(g)})
    for i in unselected:
        a,b = edges[i]
        x,y = pt(),pt()
        for v,w in [(q[a],x),(x,y),(y,q[b])]:
            append(i,wedge(v,w))
    r0 = rank(cols)
    for i,(a,b) in enumerate(edges):
        if i not in unselected:
            append(i,wedge(q[a],q[b]))
    return len(vertices),len(edges),r0,rank(cols)


class TestPK(unittest.TestCase):
    def test_seven(self):
        L=wedge(E[0],E[1])
        choices = [(E[1],E[0],-1)]
        choices.extend((E[1],E[i],1) for i in [1,2,3])
        choices.extend((E[i],E[0],1) for i in [0,2,3])
        for i,(x,y,sign) in enumerate(choices):
            for j in range(7):
                self.assertEqual(numerator(x,y,j),
                                 tuple(sign*int(i==j)*u for u in L))

    def test_tensor(self):
        # Each 16x7 pencil has a diagonal left projection; its other entries
        # depend on both formal variables. Check the 224-column direct sum.
        rng=random.Random(102)
        pencil=[[[int(i==j)]+[rng.randrange(P) for _ in range(5)]
                  for j in range(2)] for i in range(2)]
        cols=[]
        for i in range(2):
            for j in range(7):
                for other in range(16):
                    col={}
                    for k in range(2):
                        for r in range(16):
                            x,y=E[r//4],E[r%4]
                            row=(k,r,other) if not i else (k,other,r)
                            col[row]=sum(a*b for a,b in zip(pencil[i][k],numerator(x,y,j)))
                    cols.append(col)
        self.assertEqual(rank(cols),224)

    def test_hinges(self):
        self.assertEqual(matrix(),(14,16,78,94))
        edges=diamond()
        common=((0,(0,0,0)),(1,(0,0,0)))
        self.assertEqual(matrix((edges.index(common),)),(14,16,81,96))

    def test_two_forests(self):
        # Every vertex is saturated by the four distinct direction types
        # in the ambient lattice. No proper induced subset reduces the
        # count below the cut lower bound used in PK2.
        graph=diamond()
        v=sorted(set(sum(graph,())))
        m=[(1<<v.index(a))|(1<<v.index(b)) for a,b in graph]
        for u in range(1,1<<len(v)):
            n=bin(u).count('1')
            boundary=4*n-2*sum((e&u)==e for e in m)
            self.assertGreaterEqual(boundary,4 if n==1 else 6)


if __name__=='__main__':
    unittest.main()
