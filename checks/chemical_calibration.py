"""Checks for the planar GeSe4 families. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_calibration as ca


class CalibratedChemistry(unittest.TestCase):
    def test_ge_ends_on_periodic_lift(self):
        # Four arms at every Ge, including the paired Ge in a dimer.
        for name in ca.TABLES:
            r = ca.sample(name)
            rows = ca.planes(name)
            n = Counter()
            degree = Counter()
            bridges = Counter()
            coarse = defaultdict(list)
            for i,j,k in product(range(3),range(3),range(len(rows))):
                lengths, dimer = rows[k]
                A = (i,j,k,'A')
                if dimer:
                    degree[A+(0,)] += 2
                    degree[A+(1,)] += 2
                    bridges[(A+(0,),A+(1,))] += 2
                    n[1] += 2
                for direction, length in enumerate(lengths):
                    a = A+(int(dimer and direction in (1,2)),)
                    b = ((i-(direction==1))%3,(j-(direction==2))%3,
                         (k-(direction==3))%len(rows),'B')
                    degree[a] += 1
                    degree[b] += 1
                    if length == 1:
                        bridges[a,b] += 1
                    n[length] += 1
                    coarse[A].append(min(length,5))
                    coarse[b].append(min(length,5))
            self.assertEqual(set(degree.values()),{4})
            self.assertEqual(len(degree),9*r['G'])
            self.assertEqual(n, Counter({l: 9*v for l,v in r['n'].items()}))
            self.assertLessEqual(max(bridges.values()),2)
            shared = [p for p,c in bridges.items() if c == 2]
            self.assertEqual(len(shared),9*r['D'])
            self.assertEqual(len({u for pair in shared for u in pair}), 2*len(shared))
            self.assertEqual(Counter(8-sum(ls) for ls in coarse.values()),
                             Counter({d: 18*v for d,v in r['ds'].items()}))

    def test_paths_both_sides_and_local_conditions(self):
        for name in ca.TABLES:
            lo, hi = (-2,1) if name in ('F','N-','NL') else (-1,2)
            last = 0
            for step in range(8*lo,8*hi+1):
                t = F(step,8)
                r = ca.sample(name,t)
                self.assertGreater(r['x'], last)
                last = r['x']
                self.assertEqual(r['T'],ca.sample(name)['T'])
                self.assertEqual(r['Delta'], 5*r['x']-1+(1-r['x'])*r['gap'])
                self.assertEqual(r['s']-r['f'],5*r['x']-1)
                self.assertEqual(sum(d*n for d,n in r['ds'].items()),r['Delta']*r['N'])
                self.assertTrue(r['Delta']*step>0 if step else r['Delta']==0)
                vertical = False
                for row,count,extra in ca.groups(name):
                    states = ca.local_profiles(row,name,t,extra)
                    self.assertEqual(sum(p for l,p in states),1)
                    self.assertTrue(all(p>=0 for l,p in states))
                    vertical |= all(l[0]<5 for l,p in states if p)
                    base = next(l for l,p in ca.local_profiles(row,name,0,extra) if p)
                    w_base = tuple(max(0,5-x) for x in base)
                    self.assertTrue(all(u>=v for u,v in zip(w_base[1:],(2,3,4))))
                    for l,p in states:
                        if not p:
                            continue
                        self.assertGreaterEqual(min(l),1)
                        self.assertLessEqual(max(l),6)
                        w = tuple(max(0,5-x) for x in l)
                        self.assertTrue(all((u-v)*step>=0 for u,v in zip(w,w_base)))
                        self.assertGreaterEqual(min(w[1:]),1)
                        self.assertGreaterEqual((sum(w)-12)*step,0)
                        if not step:
                            self.assertEqual(sum(w),12)
                self.assertTrue(vertical)

    def test_fpmd_completion(self):
        a = ca.sample('F')
        self.assertEqual(a['sigma'], ca.REFERENCE)
        self.assertEqual(a['n'][1], 54)
        self.assertEqual(a['D'],6)
        self.assertEqual(a['T'],4)
        self.assertEqual(a['x_star'],F(6,29))
        self.assertEqual(a['gap'],-F(1,24))
        self.assertEqual(a['f'],F(1,20))

    def test_same_nmr_groups(self):
        a,b = ca.sample('N-'),ca.sample('N+')
        for key in ('q','c','M','phi','A','B','C'):
            self.assertEqual(a[key],b[key])
        self.assertEqual((a['A'],a['B'],a['C']), (F(372,2400),F(522,2400),F(18,2400)))
        self.assertEqual(a['gap'], -F(3,800))
        self.assertEqual(b['gap'], F(1,150))
        self.assertEqual(a['x_star'],F(200,997))
        self.assertEqual(b['x_star'],F(75,377))
        self.assertEqual(b['sigma'][4], ca.REFERENCE[4])
        for k in ('q','c','M'):
            for r in (a,b,ca.sample('H0'),ca.sample('H1')):
                self.assertLessEqual(abs(r[k]-ca.ex.NMR[('q','c','M').index(k)]),ca.ex.WIDTH)

    def test_distance_and_extrema(self):
        a, b = ca.sample('H0'), ca.sample('H1')
        self.assertEqual(a['tv'],ca.tv_bound(a['q'],6))
        self.assertEqual(a['tv'],F(63,320))
        self.assertEqual(b['sigma'][1],(2-5*b['q']-b['sigma'][4]/5)/2)
        self.assertEqual(b['sigma'][1],F(19,240))
        for r in (a,b):
            self.assertEqual(r['q'],F(9,25))
            self.assertEqual(r['phi'],F(1,50))
            self.assertEqual(r['sigma'][4],F(5,24))
        for l in range(2,128):
            self.assertEqual(2*max(l-5,0),l-4+2*(l==2)+(l==3)-(l==5)+max(l-6,0))
        for name in ca.TABLES:
            r=ca.sample(name)
            u=r['sigma']
            self.assertEqual(2*r['gap'],r['c']-r['M']+u[1]+u[2]/3-u[4]/5)
            self.assertGreaterEqual(r['gap'],ca.star_bound(r['c'],u[4]))
            if r['gap']<=0:
                self.assertGreaterEqual(u[4],5*(5*r['c']/3-F(1,2)))

    def test_all_caps(self):
        for L in (*range(6,150),1000,1000000):
            for name in ('V','H0','H1'):
                r = ca.extreme(L,name)
                self.assertEqual(r['S'],9600)
                self.assertEqual(2*sum(r['planes'].values())+r['J'],2400)
                self.assertGreater(min(r['planes'].values()),0)
                self.assertTrue(any(ca.neutral(row)==3 for row in r['planes']))
                for row in r['planes']:
                    self.assertLessEqual(sum(min(v,5) for v in row),8)
                    self.assertEqual(min(ca.neutral(row),5)+sum(row[1:]),8)
                self.assertEqual(r['q'], F(69,200) if name=='V' else F(9,25))
                self.assertEqual(r['sigma'][5],F(5,24))
                self.assertLess(r['x_star'],F(1,5))
                if name=='H1':
                    self.assertEqual(r['sigma'][2],F(59,300)-F(47,100*(L-2)))
                else:
                    self.assertEqual(r['tv'],ca.tv_bound(r['q'],L))
                if L==6 and name!='V':
                    t=ca.sample(name)
                    self.assertEqual(r['x_star'],t['x_star'])
                    self.assertEqual(r['planes'],{tuple(map(int,tag)): k
                                     for tag,k in ca.TABLES[name][1].items()})

    def test_low_side_star_requirement(self):
        for star in product(range(1,8),repeat=4):
            d = 8-sum(min(5,l) for l in star)
            h = sum(l>=5 for l in star)
            self.assertLessEqual(5*star.count(1),12+3*h+3*max(0,d))
            if d<=0:
                self.assertLessEqual(star.count(1),3)
                self.assertLessEqual(star.count(1),2+sum(l>=5 for l in star))


    def test_separate_optima_and_gap(self):
        plus, low = ca.sample('N+'), ca.sample('NL')
        self.assertEqual(plus['tv'],F(251,800))
        self.assertEqual(low['tv'],F(781,2400))
        self.assertEqual(low['x_star'],F(50,247))
        self.assertEqual(low['tv']-plus['tv'],F(7,600))
        for row in (plus,low):
            self.assertEqual((row['c'],row['phi']),(F(33,100),F(1,20)))
        for star in product(range(1,9),repeat=4):
            k=star.count(1)
            d=8-sum(min(5,v) for v in star)
            h=sum(v>=5 for v in star)
            if d>=0:
                self.assertLessEqual(k,2+h+d)
            if d<=0:
                self.assertLessEqual(sum(v for v in star if 2<=v<=4),8*(3-k))
        self.assertEqual(F(22,100)-F(5,24)-F(1,200)-F(1,200),F(1,600))

    def test_sharp_c_and_pentamer_bound(self):
        # A fixed composition witness. Its neutral row, if naively prolonged,
        # would lose the positive direction-0 connections.
        counts = {1: 936, 4: 10, 5: 100, 6: 154}
        tab = ca.ex.classes(counts)
        self.assertEqual(tab['S'], 2400)
        phi = F(144,2400)
        c = tab['q']-phi
        self.assertEqual(c, F(33,100))
        self.assertEqual(tab['U']-phi, F(1,240))
        self.assertEqual(tab['U']-phi, ca.star_bound(c,F(5,24)))
        self.assertEqual(ca.star_bound(c,F(5,24)+F(1,200)), F(11,3000))


if __name__ == '__main__':
    unittest.main()
