"""Integer/fraction audit for CHEMICAL_SEGREGATION.md.

Every equality here is finite. The pressure target follows by continuity
as proved in the article; this file does not fit a mixing probability.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import runpy
import unittest

SIGMA=tuple(product((0,1),repeat=3))
PAIR={
    (0,0,0):(),
    (1,0,0):((1,2),),
    (0,1,0):((2,3),),
    (0,0,1):((4,5),),
    (1,1,0):((1,2),(3,4)),
    (1,0,1):((1,2),(4,5)),
    (0,1,1):((2,3),(4,5)),
    (1,1,1):((1,2),(4,5)),
}
LINES='RURUR'*37+'D'*250+'R'*262+'U'*176+'T'*127
D=F(1,4)
U=F(37,256000)
TARGET=82*U
RATIO={'inner':F(8,64),'collar':F(19,64),
       'positive':F(37,128),'negative':F(37,128)}


def first(letter,n):
    return {i for i,c in enumerate(LINES) if c==letter
            and LINES[:i].count(letter)<n}


def periodic(length):
    for j,c in enumerate(LINES):
        equal=length[j]
        assert c=='T' or equal in ({5,6} if c=='D' else
                ({4,5,6} if c=='R' else {4,5}))
        assert c!='T' or equal==3


def signs(region,tau,bits):
    x=[0]*1000
    if region=='inner':
        for j in range(37):
            x[5*j:5*(j+1)]=[bits[0],-1,bits[1],-1,bits[2]]
    elif region=='positive':
        for j in first('R',80):
            x[j]=1
    else:
        count=37 if region=='collar' else 34-32*tau
        for j in first('U',count):
            x[j]=-1
    return x


def lengths(signs,maximum=False):
    return [(6 if maximum else 5)-d if d==0 and c in 'RD'
            else 4-d if c=='U' else 3 if c=='T' else 5-d
            for d,c in zip(signs,LINES)]


def energy_bound(odd):
    return (80+4*odd)*U


def whole_cube(b):
    return (b//2)**3,(3*b//4)**3-(b//2)**3,b**3-(3*b//4)**3


def powers(start,stop,q=36):
    return [(x in range(start,stop)) for x in range(q)]


def population(tau,t):
    J,P=104*U,(104-32*tau)*U
    a=F(623,2000)
    Z=D+J-P+t
    r=Z/(a-J)
    assert 0<r<1
    # Uniform (independent) bits suffice because single-bit frequencies
    # do not depend on odd-state mixtures.
    moments=Counter()
    activated=Counter()
    for region,v in RATIO.items():
        for bits in SIGMA if region=='inner' else [(0,0,0)]:
            f=v/2000/(8 if region=='inner' else 1)
            sign=signs(region,tau,bits)
            activated[1]+=f*sign.count(1)
            activated[-1]+=f*sign.count(-1)
            for maximum,prob in ((False,1-r),(True,r)):
                candidates=lengths(sign,maximum)
                periodic(candidates)
                q=Counter(candidates)
                q[1]+=250*2 + 2000+623
                q[2]+=250
                q[3]+=127
                for size,amount in q.items():
                    moments[size]+=f*prob*amount
    return activated,moments

class Segregation(unittest.TestCase):
    def test_lines(self):
        self.assertEqual(Counter(LINES),dict(D=250,R=373,U=250,T=127))
        for tau,region,bits in product([-1,0,1],RATIO,SIGMA):
            x=signs(region,tau,bits)
            for maximum in (False,True):
                lens=lengths(x,maximum)
                periodic(lens)
                for j,k in enumerate(lens):
                    y=3 if LINES[j]=='T' else 2 if LINES[j]=='U' else 1
                    self.assertEqual(8-min(k,5)-y-1-1,x[j])

    def test_six_curves(self):
        for t in (F(-24,100),F(-1,10),F(),F(3,100)):
            for tau in (-1,0,1):
                activated,m=population(tau,t)
                J,P=104*U,(104-32*tau)*U
                Z=D+J-P+t
                self.assertEqual(activated,{1:J,-1:P})
                self.assertEqual(m,{1:F('1.5615'),2:F('0.125'),3:F('0.127'),
                                4:J+F('0.125')-P,
                                5:F('0.3115')-J-Z+P,6:Z})
                self.assertEqual(sum(m.values()),F('2.25'))
                Se=sum(j*q for j,q in m.items())
                self.assertEqual(Se,F('4.5')+t)
                A=sum(max(0,j-4)*q for j,q in m.items())
                B=2*sum(q for j,q in m.items() if j>=4)
                C=m[3]
                self.assertEqual((A,B,C),(F('.5615')+t,F('.873'),F('.127')))
                self.assertEqual(A+B+C,F('1.5615')+t)
                N=Se+F('1.125')
                x=F('1.125')/N
                phi=D/Se
                net=5*x-1+(1-x)*(m[6]/Se-phi)
                self.assertEqual(net*N,J-P)
                chi=TARGET/N-max(net,0)
                self.assertGreater(chi,0)
                self.assertEqual((1-x)*phi+max(net,0)+chi,(D+TARGET)/N)
                self.assertEqual((1-x)*m[6]/Se+max(-net,0)+chi,
                                 (D+TARGET+t)/N)
                if not t:
                    self.assertEqual(phi,F(1,18))
                    self.assertEqual((A+B+C)/Se,F(347,1000))

    def test_two_label_laws(self):
        for j,k in product(range(3),repeat=2):
            dist=[Counter((b[j],b[k]) for b in SIGMA if sum(b)%2==par)
                  for par in [0,1]]
            self.assertEqual(dist[0],dist[1])
        # The 3D mask is an exact product. All 36^3 relative displacements.
        axes=[powers(4,31),powers(2,34),powers(4,31)]
        volume=27*32*27
        self.assertEqual(2*volume,36**3)
        overlap=[[sum(a[i]*a[(i+d)%36] for i in range(36))
                  for d in range(36)] for a in axes]
        for i,j,k in product(range(36),repeat=3):
            both=overlap[0][i]*overlap[1][j]*overlap[2][k]
            pair=[36**3-2*volume+both,volume-both,volume-both,both]
            self.assertEqual(pair,pair[::-1])

    def test_transport(self):
        for bits,pairs in PAIR.items():
            lines=[bits[0],-1,bits[1],-1,bits[2]]
            edge2=[0]*5
            edge3=[0]*5
            matched=set()
            for lo,hi in pairs:
                lo-=1
                hi-=1
                self.assertTrue(hi==lo+1 and hi not in matched and lo not in matched)
                matched|={lo,hi}
                s=lines[hi]
                self.assertEqual(lines[lo],-s)
                self.assertEqual(abs(s),1)
                edge2[hi]=2*s
                edge3[hi]=edge3[lo]=-s
            for j,d0 in enumerate(lines):
                ans=d0 if j not in matched else 0
                self.assertEqual(d0-edge2[j]-edge3[j],ans)
                self.assertEqual(d0+edge2[(j+1)%5]+edge3[j],ans)
                self.assertGreaterEqual(4-abs(edge2[j]),2)
                self.assertGreaterEqual(4-abs(edge3[j]),3)
            left=[d for j,d in enumerate(lines) if j not in matched]
            self.assertFalse(1 in left and -1 in left)
            self.assertEqual(left.count(1),int(sum(bits)==3))

    def test_pressure_bracket(self):
        for b in (64000,128000,800000):
            volumes=whole_cube(b)
            self.assertEqual([F(x,b**3) for x in volumes],
                             [F(8,64),F(19,64),F(37,64)])
            ncut=3*b*b+6*((b//2)**2+(3*b//4)**2)
            error=F(4*ncut,2*b**3)
            self.assertLess(error,F(16,b))
            self.assertLess(energy_bound(0)+error,TARGET)
            self.assertGreater(energy_bound(1)-error,TARGET)
            self.assertEqual(energy_bound(F(1,2)),TARGET)


if __name__=='__main__':
    unittest.main()
