"""Independent counting and quadrature checks for the seven-state model."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import dist,sin,pi,cos
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import chemical_shell_geometry as g
from research import chemical_shell_fit as fit
from research import chemical_shell_obstruction as b


def aperture(x):
    def z(t):return (sin(t)/t)**4 if t else 1
    def w(r):return z(5.875*(x-r))+z(5.875*(x+r))
    return w(6.85)-1.1*w(7.45)


def simpson(x,t):
    n=200
    def a(i):
        y=x+t*(2*i/n-1)
        return (y/x)*aperture(y)
    return sum(a(i)*(1 if i in (0,n)else 2+2*(i%2))for i in range(n+1))/(3*n)


def raw(delta):
    """Ordered pairs from raw names, all signs of gain, no canonical collapse."""
    T,X=g.load()
    modes=g.distribution(delta)
    p={k:tuple(q/g.H for q in x) for k,x in X.items()}
    weights=Counter()
    classes=Counter(g.ORDER)
    slots={s:sorted(set(q for path,_ in g.d.paths(s)for q in path)) for s in modes}
    for y in range(-3,4):
        for i,s in enumerate(g.ORDER):
            weights[y,s,g.ORDER[(i+y)%1000]]+=1
    totals=[0.,0.,0.]
    vals=[0.,0.,0.]
    for a in product(range(-3,4),repeat=3):
        shift=tuple(sum(l*v for l,v in zip(col,a))/g.H for col in zip(*T))
        if sum(x*x for x in shift)>32**2:continue
        plus={k:tuple(x+y for x,y in zip(q,shift)) for k,q in p.items()}
        for u,m in modes.items():
            for v,n in modes.items():
                if any(a):
                    k=float(weights[a[1],u[0],v[0]]*m*n/(classes[u[0]]*classes[v[0]]))
                else:k=float(m)if u==v else 0.
                if k==0:continue
                for x in slots[u]:
                    for y in slots[v]:
                        if not any(a)and x==y:continue
                        r=dist(p[x],plus[y])
                        if r>12:continue
                        i=int(x=='B' or x[1]=='A')+int(y=='B' or y[1]=='A')
                        totals[i]+=k
                        vals[i]+=k*r
    # The GS total includes both orientations. Report Se neighbors per Ge.
    return [(a/m,c/m) for a,c,m in zip(totals,vals,(9000,4500,2250))]


class Templates(unittest.TestCase):
    def test_spatial(self):
        t=g.verify()
        self.assertEqual((t['pairs'],t['bonds'],t['stars'],t['chains']),(21316,71,25,21))
        self.assertGreater(t['nonbond']-.186001,2.585)
        self.assertGreater(t['mobile']-.186001,3.21)
        self.assertLess(2.37+.186001,2.585)
        self.assertLess(t['lip'],.00001)
        self.assertEqual(set(g.ADJ),{tuple(v)for v in 'DR RU UT TD UD UR RR RD'.split()})

    def test_two_paths(self):
        for sign,counts in [(-1,[3123,250,254,220,183,470]),(1,[3123,250,254,280,63,530])]:
            z=sign*F(3,200)
            n=g.census(z)
            self.assertEqual([n[i]for i in range(1,7)],counts)
            self.assertEqual(sum((i-4)*n[i] for i in (5,6)),1123)
            self.assertEqual(n[6]-500,sign*30)
            self.assertEqual(sum(2*v for v in n.values()),9000)
            nodes=[(-623,373,0,0),(30*sign,0,0,250+30*sign),
                   (0,max(0,sign*30),max(0,-30*sign),250+30*sign),(373,0,250,373)]
            nodes.sort()
            for x,y in zip(nodes,nodes[1:]):
                for i in range(11):
                    t,j,p,u=[a*(10-i)+e*i for a,e in zip(x,y)]
                    self.assertLessEqual(j+u,3730)
                    self.assertEqual(t,u-2500-j+p)
                    self.assertEqual(j>0,t<300*sign)
                    self.assertEqual(p>0,t>300*sign)

    def test_angle_law(self):
        # Two threshold signs with identical per-type angle environment counts.
        ans=[]
        for z in (-fit.D,fit.D):
            c=Counter()
            for s,m in g.distribution(z).items():
                if s[0]in 'DRU':
                    for k in g.classes(s):c[k]+=m
            ans.append(c)
        self.assertEqual(ans[0],ans[1])
        self.assertEqual(ans[0]['middle'],1123)
        self.assertEqual(len(ans[0]),13)

    def test_all_pairs(self):
        for z in (-fit.D,fit.D):
            for arr,(n,r) in zip(fit.hist(z)[:3],raw(z)):
                self.assertAlmostEqual(sum(arr.values()),n,places=7)
                self.assertAlmostEqual(sum(j*m/1000 for j,m in arr.items()),r,places=6)

    def test_numerical_examples(self):
        for (a,d,j,k),p,q,(neg,pos) in fit.diagnostics().values():
            self.assertAlmostEqual(j,1.42083,places=5)
            self.assertAlmostEqual(k,1.59736,places=5)
            self.assertLess(p,.033)
            self.assertLess(q,.073)
            self.assertLess(neg[0],-.92)
            self.assertGreater(pos[0],1.66)


class Obstruction(unittest.TestCase):
    def test_data(self):
        total,sig,mis,dens,demo=b.data()
        self.assertLess(demo,1295000)
        def f(c,k):
            t=k/11.75
            m,d=((2/3-t*t+.5*t**3,-2*t+1.5*t**2) if t<=1 else
                 ((2-t)**3/6,-(2-t)**2/2))
            return k*(c*m*sin(k*c)-d*cos(k*c)/11.75)/58.75
        w=[f(6.85,i/20)-1.1*f(7.45,i/20)for i in range(1,471)]
        self.assertLess(max(w[:6]),0)
        def base(c):return 4*pi*pi*.03359/5.875*(2*c*c/3+.5/5.875**2)
        x=base(6.85)-1.1*base(7.45)
        x+=sum(a*(float(v['NN'])-1)for a,v in zip(w[6:],b.sh.read()))
        self.assertAlmostEqual(x,float(total),places=11)
        self.assertAlmostEqual(sum(abs(a)*float(v['dNN'])for a,v in zip(w[6:],b.sh.read())),float(sig),places=10)
        self.assertAlmostEqual(-sum(w[:6]),float(mis),places=11)
        self.assertLess(dens,F('.0019'))

    def test_angular_averages(self):
        h,p=b.grid()
        for i in (4699,6800,13000,13700,14300,14900,15400,20111,24000):
            self.assertAlmostEqual(h[i]/(10*b.W),aperture(i/2000),places=12)
            for t in (0,1,29,160,303,480):
                v=b.kernel(i,t,h,p)/b.Q
                self.assertLess(abs(v-simpson(i/2000,t/2000)),.0000062)
        self.assertLess(b.budget(),F('.00027'))

    def test_pair_split(self):
        radii,diag,terms,box=b.geometry()
        self.assertEqual(box,(2,3,3))
        self.assertEqual(len(radii),14908)
        for x in (0,114,480):
            vals=b.interpolant(radii,x,*b.grid())
            for parts in terms:
                for h,m,n,u,v,mat in parts:
                    s=b.split(vals,[[]for _ in b.ST],[(h,m,n,u,v,mat)])
                    for i,j in product(u,v):
                        both=mat[i,j]
                        if h==0 and m==n:both=both+mat[j,i]
                        self.assertLessEqual(s[h,i,n]+s[-h,j,m],2*sum(vals[q]for q in both))

    def test_pricing(self):
        y=b.label(b.minima())
        self.assertEqual(len(b.words()),915)
        for (w,i),z in zip(b.words(),b.minima()):
            fee=b.PRICES[b.LET.index(w[3])]*b.Q//5
            self.assertGreaterEqual(z-4*b.N[i]*b.Q-fee,y[w[1:]]-y[w[:-1]])
        self.assertGreater(b.lower(),F('-1.668'))
        self.assertLess(b.upper(),F('-2.303'))
        self.assertLess(b.upper(10,2*10**7),F('-1.787'))
        self.assertGreater((b.lower()-b.upper(3,0))*b.sh.VOLUME,41582000)


if __name__=='__main__':unittest.main()
