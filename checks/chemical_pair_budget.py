"""Independent numerical and graph checks of the GeSe4 pair/arm tests."""
from collections import Counter
from csv import DictReader
from fractions import Fraction as F
from math import acos, comb, cos, dist, factorial, pi, sin, sqrt
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from research import chemical_pair_budget as cp
from research import chemical_pair_profile as pp


def transform(b,n,A,top):
    """Symmetric-cardinal definition rather than its reflected implementation."""
    k=n/20
    t=k/(2*A)
    def spline(x,order):
        p=top-order
        u=(top+1)/2
        # reflection keeps powers small near the end of the support
        return sum((-1)**(j+order)*comb(top+1,j)*max(0,u-x-j)**p
                   for j in range(top+2))/factorial(p)
    base=4*pi**2*.03359/A*(b*b*spline(0,0)-spline(0,2)/(2*A)**2)
    wt=k/(10*A)*(b*spline(t,0)*sin(k*b)-spline(t,1)*cos(k*b)/(2*A))
    return base,wt


def float_weights(mode):
    core=mode=='core'
    channels={'core':[(1.1,1)],'single':[(3.58,1)],
              'all':[(3.55,.13),(3.60,.49),(3.95,.22),(4.15,.16)]}[mode]
    with (ROOT/'research/data/gese_range_bt.csv').open() as f:
        rows=[{s:float(z)for s,z in row.items()}for row in DictReader(f)]
    sn=sc=missing=total=0.
    for n in range(1,471):
        parts=[(w,transform(b,n,2.35 if core else 5.875,9 if core else 3))
               for b,w in channels]
        if n==1:
            total=sum(w*r[0] for w,r in parts)
        wt=sum(w*r[1] for w,r in parts)
        if n<7:
            missing+=abs(wt)
            continue
        d=rows[n-7]
        total+=wt*(d['NN']-1+(0 if core else 5*(.2+d['NCminus02'])))
        sn+=abs(wt)*d['dNN']
        sc+=abs(wt)*5*d['dNC']
    return (total,sn,missing) if core else (total,sn,sc,missing)


def thermal(r,R):
    """Simpson integral against the exact density of a difference projection."""
    def one(w):
        x=abs(w)
        prob=.6-.75*x**2+.375*x**3-3*x**5/160
        z=r+R*w
        y=0
        for b,p in [(3.55,.13),(3.60,.49),(3.95,.22),(4.15,.16)]:
            t=5.875*(z-b)
            y+=p*((sin(t)/t)**4 if t else 1)
        return (1+R*w/r)*prob*y
    n=400
    return sum((1 if j in (0,n) else 4 if j%2 else 2)*one(4*j/n-2)
               for j in range(n+1))*4/(3*n)


def anchor(d,alpha):
    """Compute all three partner distances directly in Cartesian coordinates."""
    L=2.37
    u=d/(2*L)
    v=sqrt(1-u*u)
    result=[]
    for j in range(3):
        t=alpha+j*2*pi/3
        c,s=sqrt(8/9)*cos(t),sqrt(8/9)*sin(t)
        z=(L*(-u/3+c*v),L*(-v/3-c*u),L*s)
        result.append(dist((d,0,0),z))
    return sorted(result)


def partitions(left,parts,cap=99):
    if parts==0:
        if not left:
            yield ()
        return
    for j in range(min(cap,left-parts+1),0,-1):
        if j*parts<left:
            break
        for p in partitions(left-j,parts-1,j):
            yield (j,)+p


class Tests(unittest.TestCase):
    def test_data(self):
        for name,fn in [('core',cp.core_readout),
                        ('single',lambda:cp.ge_readout(True)),('all',cp.ge_readout)]:
            for actual,ref in zip(fn(),float_weights(name)):
                self.assertAlmostEqual(float(actual),ref,places=10)
        self.assertGreater(cp.core_required(3),1623700)
        self.assertLess(cp.core_cap(),F('.000262'))

    def test_processed(self):
        # Two-point Gauss integration of each actual linear piece times r^2.
        g=cp.curves()['g4_GeGe']
        for x,y in zip(cp.GRID,cp.GRID[1:]):
            total=0.
            for (r,s),(t,u) in zip(g,g[1:]):
                if min(t,y)<=max(r,x):
                    continue
                a,b=float(max(r,x)),float(min(t,y))
                for sign in (-1,1):
                    z=(a+b+sign*(b-a)/sqrt(3))/2
                    value=float(s)+(z-float(r))*float((u-s)/(t-r))
                    total+=z*z*value*(b-a)/2
            lo,hi=cp.processed(l=x,r=y)
            self.assertLess(float(hi-lo),1.e-13)
            self.assertAlmostEqual(float(lo),4*pi*.03359*.2*total,places=11)
        self.assertGreater(cp.processed()[0],F('3.96505'))

    def test_thermal(self):
        for rad in (0,2,8,10,12):
            p=pp.profile(rad)
            for j in [3400,3441,3540,3550,3600,3820,3990,4010,4317,4489,4650]:
                approx=thermal(j/1000,rad/100)
                lo=p(j,j)/pp.UNIT
                self.assertLess(abs(lo-approx),1.01e-7)
        self.assertEqual(pp.moment(2,F(1)),F(2,5))

    def test_angular(self):
        boxes=pp.terminal_ranges()
        self.assertEqual(len(boxes),60000)
        for i in (0,1,5,24,33,55,59):
            for j in range(0,1000,17):
                for u,v in [(0.,0.),(1.,1.),(.71,.11),(.33,.94)]:
                    d=3.55+.001*(i+u)
                    psi=acos(.5+.0005*(j+v))
                    r=anchor(d,psi)
                    a,b,l1,h1,l2,h2=boxes[i*1000+j]
                    for w,h,k in [(d,a,b),(r[0]-.03,l1,h1),(r[0]+.03,l1,h1),
                                  (r[1]-.03,l2,h2),(r[1]+.03,l2,h2)]:
                        self.assertTrue(h-1.e-9<=w*1000<=k+1.e-9)

    def test_chain_count(self):
        # Enumerate chain histograms and count X--X, X--Y, Y--Y directly.
        # All allowed double-edge counts are tested as a numerical relaxation.
        seen=0
        for G in range(1,7):
            S=4*G
            for graph in partitions(S,2*G):
                sites=Counter()
                edges=Counter()
                for k in graph:
                    v='O' if k==1 else 'Y'+'X'*(k-2)+'Y'
                    sites.update(v)
                    edges.update(''.join(sorted(p))for p in zip(v,v[1:]))
                q=F(sites['X'],S)
                w=F(sum(k>=3 for k in graph),S)
                v2=F(graph.count(2),S)
                self.assertEqual(q,F(sites['O'],S))
                self.assertEqual(q-w,F(edges['XX'],S))
                self.assertEqual(F(1,2)-q-w,F(edges['YY'],S))
                self.assertEqual(2*w,F(edges['XY'],S))
                for j in range(min(G//2,graph.count(1)//2)+1):
                    phi=F(2*j,S)
                    c=q-phi
                    D=F(sum(max(k-5,0)for k in graph),S)-phi
                    self.assertEqual(D,c-3*w+F(2*graph.count(3)+graph.count(4),S))
                    self.assertTrue(max(-phi,c-3*w)<=D<=c-w)
                    K=cp.capacity(q,phi,v2)
                    self.assertEqual(K,4-4*phi-8*w)
                    self.assertGreaterEqual(D,cp.d_lower(q,phi,K))
                    if w and D<=0 and c>=F(1,4):
                        self.assertLessEqual(cp.coarse_ratio(q,w),3/c-8)
                        seen+=1
        self.assertGreater(seen,15)

    def test_same_partner_graph(self):
        for extra,v in [({4:672,5:246},-388),({3:530,6:388},0),
                        ({3:627,7:291},194)]:
            chains={1:2082,**extra}
            self.assertEqual(sum(chains.values()),3000)
            self.assertEqual(sum(k*n for k,n in chains.items()),6000)
            self.assertEqual(sum(max(k-5,0)*n for k,n in chains.items())-388,v)
            self.assertEqual(sum(n for k,n in chains.items() if k>=3),918)
        self.assertLess(cp.arm_filter(10)[3],F('.03699'))
        self.assertLess(cp.arm_filter(11)[3],F('.04110'))
        self.assertLess(cp.arm_filter(12)[3],F('.04560'))

    def test_fpmd_transfer(self):
        x,y,z,j,low,high,gap=cp.fpmd()
        self.assertEqual((x,y,z),(F('.16053'),F('.102'),F('.12717')))
        self.assertGreater(j,F('1.01248'))
        self.assertGreater(low,F('.86270'))
        self.assertLess(high,F('.81643'))
        self.assertGreater(gap,F('.00547'))
        self.assertLess(cp.fpmd(e=F('.05'))[-1],0)
        self.assertGreater(cp.fpmd(mismatch_x=F('.00252'))[-1],0)
        self.assertGreater(cp.fpmd(mismatch_y=F('.00547'))[-1],0)

    def test_composition(self):
        self.assertEqual(cp.composition_envelope(F('.2'))[0],F(16,23))
        for s0 in map(F,('0','.001','.0015','.002','.004')):
            j,obs=cp.composition_envelope(pure=s0)
            for ix in (1995,1998,2000,2001):
                x=F(ix,10000)
                d=1-4*x/(1-x)
                for k in range(330,381):
                    c=F(k,1000)
                    q=max(F('.69')-c,c+d)
                    w=(c-s0)/3
                    if q+w<=(1+d)/2:
                        self.assertLessEqual(cp.coarse_ratio(q,w,(1+d)/2),j)
        self.assertLess(cp.composition_envelope(pure=F('.0015'))[1],
                        cp.fpmd()[4])
        self.assertGreater(cp.composition_envelope(pure=F('.002'))[1],
                           cp.fpmd()[4])

    def test_numbers(self):
        self.assertLess(cp.upper(),F('2.77710'))
        self.assertLess(cp.upper(single=True),F('3.39542'))
        self.assertGreater(cp.rms2(F('.05')),F('.04969')**2)
        for step in range(1,231):
            c=F(3300+2*step,10000)
            q=max(c,F('.69')-c)
            if q+c/3<=F('.5'):
                self.assertLessEqual(cp.coarse_ratio(q,c/3),F(16,23))
        self.assertEqual(cp.nmr_limit(True)[4],F(16,23))
        self.assertEqual(cp.nmr_limit(True,F('.05'))[4],F(27,121))
        self.assertEqual(cp.ratio_ceiling(F('.33'))[1],F(12,11))
        self.assertIsNone(cp.ratio_ceiling(F('.33'),10)[1])
        self.assertLess(cp.ratio_ceiling(F('.33'),11)[1],F('.10891'))
        self.assertLess(cp.ratio_ceiling(F('.33'),12)[1],F('.24024'))
        self.assertGreater(cp.chemical_bound(F('.33'),max_radius=10),F('.00207'))
        self.assertGreater(cp.chemical_bound(F('.33'),nu2=F('.0108')),0)
        q,p,v,_=cp.CASES['90L limit']
        self.assertEqual(cp.L-cp.capacity(q,p,v),F('.96'))
        self.assertGreater(cp.network_floor(q,p)-cp.upper(),F('.00656'))
        for L in (4,6,10,50):
            V=L**3
            t=q+F(95,800*V)
            u=v-F(190,800*V)
            self.assertEqual(cp.capacity(t,p,u),F('2.91')-F(95,100*V))
            self.assertEqual(cp.network_floor(t,p)-cp.network_floor(q,p),
                             F('.31464')/V)


if __name__=='__main__':
    unittest.main()
