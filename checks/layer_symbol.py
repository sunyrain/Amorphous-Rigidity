"""Offline checks for the layer symbol proof; no compiler needed for the archive."""
import json
from itertools import islice
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import layer_symbol as a
c,pg,lr=a.c,a.pg,a.lr


def determinant(n,mat,indices,scale,p):
    """Independent direct determinant of t S - U V at a scalar t."""
    q=[[] for k in range(n)]
    def insert(h,w):
        if w:q[min(w)].append((h,w))
    for h,i in enumerate(indices):
        row,diff=mat[i]
        r={k:(scale*row.get(k,0)-diff.get(k,0))%p for k in set(row)|set(diff)}
        insert(h,{k:x for k,x in r.items() if x})
    prod=1
    perm=[]
    for k,Q in enumerate(q):
        if not Q:return 0
        pos=min(range(len(Q)),key=lambda j:len(Q[j][1]))
        h,y=Q.pop(pos)
        perm.append(h)
        prod=prod*y[k]%p
        inv=pow(y[k],-1,p)
        for i,row in Q:
            x=row[k]*inv%p
            for j,t in y.items():
                row[j]=(row.get(j,0)-x*t)%p
                if not row[j]:del row[j]
            insert(i,row)
        Q.clear()
    cycles=0
    seen=set()
    for j in range(n):
        if j in seen:continue
        cycles+=1
        while j not in seen:seen.add(j);j=perm[j]
    return (-prod if (n-cycles)%2 else prod)%p


def eval_poly(poly,t,p):
    r=0
    for v in reversed(poly):r=(r*t+v)%p
    return r


class LayerSymbol(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=json.loads(a.ARCHIVE.read_text())
        cls.primes=list(islice(a.prime_stream(),1100))
        cls.pencils={key:a.pencil(key) for key in a.DEFAULT}

    def test_certificate_dimensions(self):
        self.assertEqual([d['code'] for d in self.data],list(a.DEFAULT))
        for d in self.data:
            soft,n,mat=self.pencils[d['code']]
            self.assertEqual((soft,n,len(mat)),(d['soft'],d['n'],d['rows']))
            self.assertEqual(n,len(mat) if soft else 3*c.N-len(lr.pins(d['code'])))
            self.assertEqual(d['skipped'],[])
            self.assertGreater(9*d['tested'],8*n)
            self.assertTrue(d['enough'])
            self.assertIn(d['prime'],self.primes[:d['tested']])
            self.assertEqual(d['order0']+d['order1']+len(d['reduced'])-1,d['crossing'])

    def test_independent_det(self):
        # Verify the archived reduced polynomial at two nontrivial evaluations
        # directly on the large sparse matrix, bypassing the transfer algorithm.
        for d in self.data:
            soft,n,mat=self.pencils[d['code']]
            p=d['prime']
            ix=a.select(n,mat)
            q=d['reduced']
            expected=[]
            for t in (3,271):
                det=determinant(n,mat,ix,t,p)
                poly=pow(t,n-d['crossing']+d['order0'],p)*pow(t-1,d['order1'],p)
                poly=poly*eval_poly(q,t,p)%p
                self.assertNotEqual(det,0)
                expected.append(det*pow(poly,-1,p)%p)
            self.assertEqual(expected[0],expected[1])

    def test_reflection(self):
        for d in self.data:
            p=d['prime']
            q=d['reduced']
            h=a.reflected(q,p)
            for t in range(8):
                self.assertEqual(eval_poly(h,t,p),eval_poly(q,1-t,p))
            self.assertEqual(a.gcd_degree(q,h,p),0)
        # Reject repeated or paired eigenvalues with lambda+mu=1.
        p=self.primes[0]
        for f in ([(-pow(2,-1,p))%p,1],[2,p-1,1]):
            self.assertGreater(a.gcd_degree(f,a.reflected(f,p),p),0)

    def test_unwrapped_walks_and_shortest_free_chain(self):
        from collections import deque
        count=0
        for code in a.DEFAULT:
            coords=pg.coordinates(code)
            ge,bonds=c.atom_graph(*pg.getrules(code))
            adj=c.adjacency(ge,bonds)
            todo=deque([(76,c.ZERO,0)])
            seen={(76,c.ZERO)}
            missing=set(range(c.N))
            targets={(76,(1,0,0)),(76,(0,1,0)),(76,(0,0,1))}
            while missing or targets:
                i,g,d=todo.popleft()
                self.assertLessEqual(d,21)
                missing.discard(i)
                targets.discard((i,g))
                for j,h in adj[i]:
                    node=j,c.add(g,h)
                    if node not in seen:
                        todo.append((*node,d+1));seen.add(node)
            for seq in lr.chains(ge,adj):
                if len(seq)!=7:continue
                count+=1
                cols=lr.columns(seq[2:5])
                edges=list(zip(seq[1:5],seq[2:6]))+list(zip(seq[:5],seq[2:]))
                mat=[lr.matrix_row(coords,r,s,cols) for r,s in edges]
                self.assertEqual(len(list(lr.independent(mat))),9)
        self.assertEqual(count,6)


if __name__=="__main__":
    unittest.main()
