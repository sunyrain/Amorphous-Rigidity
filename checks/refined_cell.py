"""Regression checks for both new embeddings, including the layer spectra."""
import json
from pathlib import Path
from itertools import islice
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import refined_cell as r, layer_symbol as s
from checks.layer_symbol import determinant,eval_poly
pg=r.pg


class AdditionalGeometries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pairs={src:[r.g.Geometry(code,src) for code in pg.DUO]
                   for src in (pg.COORDS,pg.PAIR,pg.MATCH)}

    def test_geometry_and_rank(self):
        self.assertEqual(len(r.atoms_moved()),10)
        for src in (pg.PAIR,pg.MATCH):
            a,b=self.pairs[src]
            self.assertEqual(a.by_pair['GeGe'],b.by_pair['GeGe'])
            self.assertEqual([i for i in range(pg.c.N) if a.pos[i]!=b.pos[i]],r.atoms_moved())
            with self.assertRaises(ValueError):pg.coordinates('000010',src)
            for code,w in zip(pg.DUO,(0,6)):
                for prime in (pg.c.PRIME,1000033):
                    data,ext=pg.check(code,src,prime=prime)
                    self.assertEqual(data[4:7],(1110,1110+w,w))
                    self.assertLess(ext[1],2.42)
                    self.assertGreater(ext[2],2.97)
                self.assertEqual(r.check_chains(code,src),{1:105,2:8,3:14,4:11,6:1,7:13})

    def test_short_ranges(self):
        self.assertEqual(list(map(len,r.targets())),[95,282,1257])
        obs=r.g.radial()
        self.assertAlmostEqual(obs['GeGe'][3],1.91978230,7)
        self.assertAlmostEqual(obs['SeSe'][1],.06880372,7)
        for src,gg,ss in [(pg.COORDS,19,(247,249)),(pg.PAIR,71,(12,11)),(pg.MATCH,73,(10,10))]:
            for x,num in zip(self.pairs[src],ss):
                self.assertEqual(x.count('SeSe',2890,3150),num)
                self.assertEqual(x.count('GeGe',3400,3800),gg)
                if src==pg.MATCH:
                    for t in r.KEYS:self.assertAlmostEqual(x.mz(t),obs[t][4],delta=2.e-6)
                if src!=pg.COORDS:
                    self.assertLess(max(r.rms(x)),.09)

    def test_held_out_distance_ranges(self):
        for old,new in zip(self.pairs[pg.COORDS],self.pairs[pg.PAIR]):
            for zone,(a,b) in enumerate(r.WINDOWS):
                for tag,(p,q) in enumerate(zip(r.discrepancy(old,a,b),r.discrepancy(new,a,b))):
                    self.assertEqual(p[0]<q[0],zone==1 and tag==0)
                    self.assertGreaterEqual(q[1],abs(q[2]))

    def test_independent_determinants(self):
        for src,name in [(pg.PAIR,'refined'),(pg.MATCH,'matched')]:
            meta=json.loads((pg.c.DATA/(name+'_layer.json')).read_text())
            self.assertEqual([m['code'] for m in meta],list(pg.DUO))
            for m in meta:
                soft,n,mat=s.pencil(m['code'],src)
                self.assertEqual((n,len(mat),soft),(m['n'],m['rows'],m['soft']))
                self.assertTrue(m['enough'] and m['tested']*9>8*n and not m['skipped'])
                p=m['prime']
                q=m['reduced']
                self.assertIn(p,list(islice(s.prime_stream(),m['tested'])))
                self.assertEqual(s.gcd_degree(q,s.reflected(q,p),p),0)
                ix=s.select(n,mat)
                self.assertEqual(sum(bool(mat[i][1]) for i in ix),m['crossing'])
                self.assertEqual(m['order0']+m['order1']+len(q)-1,m['crossing'])
                ratios=set()
                for t in [3,73,631]:
                    d=determinant(n,mat,ix,t,p)
                    self.assertNotEqual(d,0)
                    pred=pow(t,n-m['crossing']+m['order0'],p)*pow(t-1,m['order1'],p)
                    pred=pred*eval_poly(q,t,p)%p
                    ratios.add((d*pow(pred,-1,p))%p)
                self.assertEqual(len(ratios),1)


if __name__=='__main__':
    unittest.main()
