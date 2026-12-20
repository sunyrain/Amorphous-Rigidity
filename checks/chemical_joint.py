"""Enumerate finite chain inventories and test noise/cross-ratio identities."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import chemical_joint as j


def chains(seq):
    letters=Counter()
    pairs=Counter()
    n=0
    for ell in seq:
        for p in range(1,ell+1):
            outside=sum(int(0<t<ell+1) for t in (p-1,p+1))
            if outside<2:
                letter=['G','M'][outside]
            else:
                second=sum(int(0<t<ell+1) for t in (p-2,p+2))
                letter='CBA'[second]
            letters[letter]+=1
            if p>1:
                pairs[''.join(sorted((prior,letter)))]+=1
            prior=letter
            n+=1
    A,B,C=[F(letters[c],n)for c in 'ABC']
    u=F(sum(max(ell-5,0)for ell in seq),n)
    claimed=j.class_pairs(A,B,C,A+B+C,u)
    assert {a:int(h*n) for a,h in claimed.items() if h}==dict(pairs)
    return u


class Joint(unittest.TestCase):
    def test_chain_table(self):
        # Complete any short list of non-single chains to average length two.
        for seq in product(range(2,11),repeat=3):
            chains(seq+(1,)*(sum(seq)-6))

    def test_signed_detector(self):
        j.probe()
        j.short_bounds()
        self.assertLess(j.max_weight(),F('.20363'))
        self.assertLess(j.max_weight()/F('.5866'),F('.34713'))

    def test_response_elimination(self):
        for i,r in enumerate(j.calibration()):
            u=j.PHI+F(i-1,300)
            p=j.class_pairs(j.AA,j.BB,j.CC,j.Q,u)
            eta={'A':F(1,3),'B':F(7,3)}
            obs={v:17*h*eta[v[0]]*eta[v[1]]for v,h in p.items() if set(v)<=set('AB')}
            self.assertEqual(4*obs['AA']*obs['BB']/obs['AB']**2,r)
            self.assertEqual(j.side(r),i-1)

    def test_resolution_loss(self):
        maps={'A':[F(2,3),F(1,6),F(1,6)],'B':[F(1,3),F(2,3),0],
              'C':[0,0,1],'M':[0,1,0]}
        def filtered(u):
            pairs=j.class_pairs(j.AA,j.BB,j.CC,j.Q,u)
            return [[sum(h*(maps[a][x]*maps[b][y]+maps[a][y]*maps[b][x])
                         for (a,b),h in pairs.items())for y in range(3)]for x in range(3)]
        r=filtered(j.PHI-F(1,300))
        s=filtered(j.PHI+F(1,300))
        v=[a-b for a,b in zip(maps['A'],maps['B'])]
        tv=F(0)
        for x,y in product(range(3),repeat=2):
            self.assertEqual(s[x][y]-r[x][y],F(2,150)*v[x]*v[y])
            tv+=abs(s[x][y]-r[x][y])/2
        self.assertEqual(tv,F(4,150)*(sum(map(abs,v))/2)**2)


if __name__=='__main__':
    unittest.main()
