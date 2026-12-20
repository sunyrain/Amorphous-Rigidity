"""Integer certificates of the local layered reductions for all 216 cells.

Run with python3 -B checks/layer_rows.py. The sparse candidate inverse uses
floating point only to propose integers. Every bound uses those integers.
"""
from collections import Counter
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import layer_rows as lr

pg,c = lr.pg,lr.c
S = 10**18


def choose_pins(edges):
    """Choose a square minor of a finite rigidity matrix, solely for rank."""
    pts = sorted({p for e in edges for p in e})
    a = pts[0]
    b = max(pts,key=lambda v:abs(v[0][0]-a[0][0]))
    x = b[0][0]-a[0][0]
    y = b[0][1]-a[0][1]
    d = max(pts,key=lambda v:abs((v[0][0]-a[0][0])*y-(v[0][1]-a[0][1])*x))
    assert len({a,b,d})==3
    return {(a,k) for k in range(3)} | {(b,1),(b,2),(d,2)}


def candidate(M):
    """Propose C near S M^{-1} by sparse pivoting. No trusted tolerance."""
    n = len(M)
    A = [{k:float(x) for k,x in row.items()} for row in M]
    B = [{i:1.0} for i in range(n)]
    bycol = {k:set() for k in range(n)}
    for i,row in enumerate(A):
        for k in row:
            bycol[k].add(i)
    history = []
    while bycol:
        col = min(bycol,key=lambda k:len(bycol[k]))
        active = bycol.pop(col)
        i = max(sorted(active),key=lambda i:abs(A[i][col]))
        scale = A[i].pop(col)
        u = {k:x/scale for k,x in A[i].items()}
        v = {k:x/scale for k,x in B[i].items()}
        history.append((col,u,v))
        for k in u:
            bycol[k].discard(i)
        for j in active-{i}:
            s = A[j].pop(col)
            for k,x in u.items():
                y = A[j].get(k,0.)-s*x
                if y:
                    A[j][k] = y
                    bycol[k].add(j)
                elif k in A[j]:
                    A[j].pop(k)
                    bycol[k].discard(j)
            bj = B[j]
            for k,x in v.items():
                bj[k] = bj.get(k,0.)-s*x
    C = [None]*n
    for col,u,v in reversed(history):
        for k,x in u.items():
            for j,y in C[k].items():
                v[j] = v.get(j,0.)-x*y
        C[col] = v
    return [[round(row.get(i,0.)*S) for i in range(n)] for row in C]


@lru_cache(None)
def safe_radius(edges,free):
    """Certified integer radius in millionths of an angstrom per layer."""
    if not free:
        skip = choose_pins(edges)
        pts = sorted({p for e in edges for p in e})
        free = tuple((p,k) for p in pts for k in range(3) if (p,k) not in skip)
    cols = {v:j for j,v in enumerate(free)}
    n = len(edges)
    assert n==len(cols)==len(free)
    M = []
    for a,b in edges:
        d = tuple(y-x for x,y in zip(a[0],b[0]))
        M.append({cols[v,j]:s*x for v,s in ((a,-1),(b,1))
                  for j,x in enumerate(d) if (v,j) in cols and x})
    C = candidate(M)
    assert all(type(x) is int for row in C for x in row)
    C.append([0]*n)    # Missing endpoint coordinates have zero coefficients.
    R = 0
    K = {}
    for i,(a,b) in enumerate(edges):
        residual = [0]*n
        residual[i] = S
        for k,x in M[i].items():
            residual = [u-x*v for u,v in zip(residual,C[k])]
        R = max(R,sum(map(abs,residual)))
        gap = abs(a[1]-b[1])
        if gap:
            sq = [0]*n
            for k in range(3):
                ca = C[cols.get((a,k),n)]
                cb = C[cols.get((b,k),n)]
                sq = [z+(x-y)**2 for x,y,z in zip(ca,cb,sq)]
            K[i] = [gap*(isqrt(x)+1) for x in sq]
    # The iteration only proposes positive weights. Check the induced norm.
    weights = [10**10]*n
    for _ in range(32):
        product = [0]*n
        for i,row in K.items():
            product[i] = sum(x*y for x,y in zip(row,weights))
        peak = max(product)
        weights = [10**5+x*10**10//peak for x in product]
    base = R*max(weights)
    assert base<S*min(weights)
    return min((S*weights[i]-base-1)//sum(x*y for x,y in zip(row,weights))
               for i,row in K.items())


def certify(coords,edges,required,free=()):
    """Only interlayer edges depend on layer increments."""
    if all(a[1][0]==b[1][0] for a,b in edges):
        return

    def pt(node):
        return lr.point(coords,node),node[1][0]

    nodes = {v for edge in edges for v in edge}
    assert len(set(map(pt,nodes)))==len(nodes)
    pattern = tuple((pt(a),pt(b)) for a,b in edges)
    dynamic = tuple((pt(v),k) for v,k in free)
    assert safe_radius(pattern,dynamic)>=required


def canonical(i,j,g):
    return (i,j,g) if i<j else (j,i,c.neg(g))


def box_width(nodes):
    return tuple(max(h[k] for i,h in nodes)-min(h[k] for i,h in nodes)
                 for k in range(3))


class LayerRows(unittest.TestCase):
    def test_geometry(self):
        extrema = [[],[]]
        for code in pg.codes():
            coords = pg.coordinates(code)
            side,p = coords
            self.assertEqual(side,22448700)
            ge,bonds = c.atom_graph(*pg.getrules(code))
            pg.check_geometry(coords,ge,bonds)
            extrema[0].append(min(v[0] for v in p))
            extrema[1].append(max(v[0] for v in p))
            adj = c.adjacency(ge,bonds)
            for i,arms in enumerate(adj):
                d = [pg.distance_vector(*coords,i,j,g) for j,g in arms]
                for j,x in enumerate(d):
                    for y in d[:j]:
                        gram = pg.dot(x,x)*pg.dot(y,y)-pg.dot(x,y)**2
                        self.assertGreater(gram,16*pg.U**4)
        self.assertEqual((min(extrema[0]),max(extrema[1])),(-3479873,25383957))

    def test_reductions_and_radii(self):
        owners,_ = c.labels()
        doubles = set()
        for v in range(64,76):
            s = 76+2*(v-64)
            doubles.update([(owners[v],v,c.ZERO),(s,s+1,c.ZERO)])
        count = Counter()
        safe_radius.cache_clear()
        for code in pg.codes():
            edits,swap = pg.getrules(code)
            ge,bonds = c.atom_graph(edits,swap)
            adj = c.adjacency(ge,bonds)
            coords = pg.coordinates(code)
            a = code[:3].count("1")
            t = a+code[:3].count("2")
            w = code[4:].count("1")
            raw = Counter(canonical(*e) for e in c.bars(adj,bonds))
            self.assertEqual(sum(raw.values()),2*c.N+6*len(ge))
            self.assertEqual({e for e,k in raw.items() if k>1},doubles)
            self.assertTrue(all(i<j and abs(g[0])<=1 for i,j,g in raw))
            kept = lr.rows(code)
            self.assertEqual(kept,sorted(set(kept)))
            cuts = 0 if swap else 6+2*a
            self.assertEqual(len(kept),1116+5*(t+w)-cuts)
            kept = set(kept)
            available,stars = lr.stars(ge,adj,bonds,coords)
            self.assertTrue(kept<=available<=raw.keys())
            self.assertEqual(len(raw)-len(available),len(ge))
            for i,edges in stars.items():
                self.assertEqual({v for edge in edges for v in edge},
                                 {(i,c.ZERO),*adj[i]})
                self.assertEqual({lr.orient(*e)[0] for e in edges}&available,
                                 {lr.orient(*e)[0] for e in edges})
                self.assertLessEqual(max(box_width([(i,c.ZERO),*adj[i]])),1)
                certify(coords,edges,100000)
                count["stars"]+=1
            if not swap:
                lift = lr.core_rows(code,stars,available)
                self.assertEqual(available-kept,lr.core_cuts(code))
                self.assertTrue(available-kept<=lift.keys())
                self.assertTrue(all(i in ge and j in ge for i,j,g in available-kept))
                all_edges = [lr.ends(row,h) for row,h in lift.items()]
                nodes = {v for edge in all_edges for v in edge}
                self.assertEqual({g[0] for i,g in nodes},{-1,0})
                self.assertEqual(box_width(nodes),(1,1,1))
                self.assertEqual(len(nodes),132+3*a)
                self.assertEqual(len({i for i,g in nodes}),len(nodes))
                self.assertEqual(sum(i in ge for i,g in nodes),39+a)
                self.assertEqual(len(lift),396+11*a)
                basis = [lr.ends(row,h) for row,h in lift.items() if row in kept]
                self.assertEqual(len(basis),3*len(nodes)-6)
                self.assertEqual({v for e in basis for v in e},nodes)
                certify(coords,basis,1000 if a else 10000)
                count["cores"]+=1
            incident = [set() for _ in range(c.N)]
            for e in raw:
                i,j,g = e
                incident[i].add(e)
                incident[j].add(e)
            pins = []
            seen = set()
            for seq in lr.chains(ge,adj):
                if len(seq)<8:
                    continue
                inside,fixed,edges = lr.chain_block(seq)
                self.assertLessEqual(max(box_width(seq)),1)
                ids = {i for i,g in inside}
                self.assertTrue(ids.isdisjoint(ge|seen))
                seen.update(ids)
                block = {lr.orient(*e)[0] for e in edges}
                self.assertEqual(block,set().union(*(incident[i] for i in ids)))
                self.assertEqual(len(block),2*(len(seq)-2)-1)
                self.assertEqual(len(fixed),len(seq)-7)
                pins.extend(3*i+k for (i,g),k in fixed)
                certify(coords,edges,100000,lr.columns(inside,fixed))
                count["chains"]+=1
            self.assertEqual(lr.pins(code),sorted(pins))
            self.assertEqual(len(set(pins)),27-3*t)
            self.assertTrue(all(k>2 and k%3==0 for k in pins))
            count["states"]+=1
        self.assertEqual(count,dict(stars=17064,cores=108,chains=2592,states=216))
        self.assertEqual(safe_radius.cache_info().misses,35)

    def test_public_examples(self):
        for code,m,n in [("000000",1110,27),("111000",1119,18),
                         ("222000",1125,18),("000100",1116,27),
                         ("000011",1120,27)]:
            self.assertEqual((len(lr.rows(code)),len(lr.pins(code))),(m,n))


if __name__=="__main__":
    unittest.main()
