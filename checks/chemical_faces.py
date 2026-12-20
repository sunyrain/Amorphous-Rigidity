"""Finite checks of the layer and allocation identities for C11--C13.

These tests do not infer any uniform large-volume claim from sampling.
"""
import unittest
from fractions import Fraction as F
from itertools import product
from random import Random

DIRECTIONS=((0,0,0),(1,0,0),(0,1,0),(0,0,1))


def move(z,i,sgn=1):
    return tuple(x+sgn*y for x,y in zip(z,DIRECTIONS[i]))


def triangle(r):
    return {(i,j,r-1-i-j) for i in range(r) for j in range(r-i)}


def gamma(S):
    return {move(y,i) for y in S for i in range(1,4)}


def perimeter(S):
    return len(gamma(S))-len(S)


def hull(S,r):
    m=tuple(map(min,zip(*S)))
    h=r-sum(m)
    return h,{tuple(a+b for a,b in zip(y,m)) for y in triangle(h)}


def components(S):
    groups=[]
    todo=set(S)
    while todo:
        row=[todo.pop()]
        for y in row:
            for i,j in product(range(1,4),repeat=2):
                z=move(move(y,i),j,-1)
                if z in todo:
                    row.append(z)
                    todo.remove(z)
        groups.append(set(row))
    return groups


class Faces(unittest.TestCase):
    def test_connected_and_row(self):
        for r in range(1,6):
            T=list(triangle(r))
            for bits in range(1,1<<len(T)):
                S={y for i,y in enumerate(T) if bits>>i&1}
                parts=components(S)
                self.assertEqual(perimeter(S),sum(map(perimeter,parts)))
                for C in parts:
                    h,H=hull(C,r)
                    self.assertTrue(C<=H)
                    self.assertEqual(perimeter(H),h+1)
                    self.assertGreaterEqual(perimeter(C),h+1)
                low=min(y[0] for y in S)
                U={y for y in S if y[0]==low}
                runs=sum((i,j-1,k+1) not in U for i,j,k in U)
                self.assertGreaterEqual(perimeter(S)-perimeter(S-U),runs)

    def test_layer_scores(self):
        rng=Random(1733)
        for r in range(1,10):
            T,U=triangle(r),triangle(r+1)
            for case in range(80):
                take=lambda A:{x for x in A if rng.randrange(2)}
                S=take(T)
                X=take(U)
                S1=take(U)
                mark=take(product(U,range(1,4)))
                hx,hy=take(U),take(T)
                G=gamma(S)
                d={x:sum(move(x,j,-1) in S for j in range(1,4)) for x in U}
                R=sum(d[x]-1 for x in G-X)
                lost=len(X-S1)
                P=sum(d[x]>=2 for x in U-S1)
                self.assertLessEqual(P,R+lost)
                self.assertGreaterEqual(len(S1),len(S)-3*perimeter(S)-P)
                edges=sum((x in X)!=(move(x,j,-1) in S) for x in U for j in range(1,4))
                nonmarks=3*(len(X)-len(S)-edges)
                self.assertEqual(nonmarks,-6*(perimeter(S)+len(X-G)+R))
                hi=sum(x in X and move(x,j,-1) in S for x,j in mark)+len(hx&X)
                lo=sum(x in X or move(x,j,-1) in S for x,j in mark)+len(hy&S)
                hi0=sum(move(x,j,-1) in S for x,j in mark)+len(hx&G)
                lo0=sum(x in G for x,j in mark)+len(hy&S)
                for real,upper in ((hi,hi0),(lo,lo0)):
                    self.assertLessEqual(2*real+nonmarks,2*upper-6*(perimeter(S)+R))

    def test_ledger(self):
        for u,v,m,low in product((0,1),repeat=4):
            score=lambda a,b:2*m*(max(a,b) if low else a*b)-3*abs(a-b)
            true=score(1-u,1-v)-score(1,1)
            for alpha in (F(0),F(1,7),F(1,2),F(7,8),F(1)):
                a=1-alpha if low else alpha
                first=3*(1-2*alpha)*u-2*m*a*u
                second=3*(2*alpha-1)*v-2*m*(1-a)*v
                residual=2*(3-m*low)*(alpha*(1-u)*v+(1-alpha)*u*(1-v))
                self.assertLessEqual(true,first+second-residual)
                if alpha==1:
                    for h1,h2 in ((F(1,3),F(3,7)),(F(0),F(1))):
                        mid=h1*first+h2*second-max(h1,h2)*residual
                        corner=(1-h1)*first+(1-h2)*second-4*(1-h2)*(1-u)*v
                        self.assertLessEqual(true,mid+corner)

    def test_route(self):
        # Enumerate both possible sublattice starts and all ordered choices
        # of a distinguished slot and the two directions for the other leg.
        for i,d in product(range(4),repeat=2):
            if i==0 or i==d:
                continue
            a,b=[k for k in range(4) if k not in (i,d)]
            for start in (0,1):
                targets=set()
                for u,v in product(range(4,8),repeat=2):
                    for j in range(4):
                        z=(0,0,0)
                        walk={(z,start)}
                        side=start
                        for leg in [a]*j+[b]*(3-j)+[a]*(u-j)+[b]*(v-3+j):
                            for _ in range(2):
                                z=move(z,d,1) if side else move(z,leg,-1)
                                side=1-side
                                self.assertNotIn((z,side),walk)
                                self.assertEqual(z[i-1],0)
                                walk.add((z,side))
                        if j==0:
                            self.assertNotIn(z,targets)
                            targets.add(z)
                        else:
                            self.assertIn(z,targets)

    def test_margins_and_constants(self):
        H=F(261,100)
        self.assertEqual(3*H/2,F(3915,1000))
        self.assertEqual(3*(3-F(39,100)-H/2),F(3915,1000))
        self.assertGreater(F(95,100)*2*F(2125,1000),4)
        a=F(1,3)-F(2,1000)
        self.assertGreater(2*a-F(95,100)*(1-a),F(2,100))
        t=F(70571963972095828,10**17)
        lam=3/(2*t)
        beta=lam*(6-2*t*t)/(8*(1-t**3/3))
        self.assertLess(abs(beta-lam**2/3),F(1,10**15))
        self.assertLess(abs(4*beta-3*lam+t/2),F(1,10**15))
        self.assertAlmostEqual(float(2*beta/25+4*lam**2/125),.265038841,places=9)


if __name__=="__main__":
    unittest.main()
