"""Checks for CHEMICAL_READING_LENGTH.md. No external dependencies."""
from collections import Counter
from itertools import combinations, product
from random import Random
import unittest


def partitions(n):
    if n == 0:
        yield ()
        return
    for old in partitions(n-1):
        for j in range(max(old,default=-1)+2):
            yield old+(j,)


def local_rank(n, edges, weights, domain):
    verts = sorted(domain)
    idx = {x:i for i,x in enumerate(verts)}
    active = [(idx[u],idx[v],w) for (u,v),w in zip(edges,weights) if u in domain and v in domain]
    def objective(labels):
        k = len(set(labels))
        return 6*(len(verts)-k)+sum(w for a,b,w in active if labels[a]!=labels[b]),k
    labels = min(partitions(len(verts)),key=objective)
    return objective(labels)[0], {v:labels[idx[v]] for v in verts}


def cards(field, k):
    off = list(product(range(-k,k+1),repeat=3))
    return {x: tuple(field.get(tuple(a+b for a,b in zip(x,y)),None) for y in off)
            for x in field}


def recover(hist, k):
    off = list(product(range(-k,k+1),repeat=3))
    large_index = dict(zip(off,range(len(off))))
    inf = (0,0,0)
    def inside(card, center):
        return tuple(card[large_index[tuple(a+b for a,b in zip(center,y))]]
                     for y in product(range(1-k,k),repeat=3))
    labels = {inside(c,inf):c for c in hist}
    if len(labels) < sum(hist.values()):
        raise ValueError("Duplicate inner neighbourhoods")
    neighbours = {}
    for index,card in labels.items():
        neighbours[index] = {}
        for i in range(3):
            for sign in (-1,1):
                d = tuple(sign*int(i==j) for j in range(3))
                if card[large_index[d]] is not None:
                    neighbours[index][d] = inside(card,d)
    start, = [name for name,nbor in neighbours.items()
              if all(sum(d)>0 for d in nbor)]
    records = {}
    todo = [(inf,start)]
    while todo:
        pos,name = todo.pop()
        if pos in records:
            assert records[pos] == labels[name][large_index[inf]]
            continue
        records[pos] = labels[name][large_index[inf]]
        for d,child in neighbours[name].items():
            todo.append((tuple(a+b for a,b in zip(pos,d)),child))
    return records


def residual(weights, k):
    n = len(weights)+1
    edges = [(x,x+1) for x in range(n-1)]
    rank, labels = local_rank(n,edges,weights,set(range(n)))
    estimate = 0.0
    for x in range(n):
        domain = {i for i in range(n) if abs(i-x)<=k}
        _, local = local_rank(n,edges,weights,domain)
        same = {i for i in domain if local[i]==local[x]}
        dens = sum(w for (i,j),w in zip(edges,weights) if {i,j}<=same)-6*(len(same)-1)
        estimate += dens/len(same)
    volumes = {}
    for x in range(n):
        same = [i for i in range(n) if labels[i]==labels[x]]
        volumes[x] = max(same)-min(same)
    return sum(weights)-rank-estimate,volumes


class ReadingLength(unittest.TestCase):
    def test_trigger_and_return(self):
        # Two legs, a one-unit central increment, an independent return.
        edges = [(0,1),(1,2),(2,3),(3,0)]
        for i,j in product((6,7,8),repeat=2):
            def rank(e,remote):
                return local_rank(4,edges,[i,e,j,remote],set(range(4)))
            a,la = rank(3,2)
            b,lb = rank(4,2)
            c,lc = rank(3,6)
            d,ld = rank(4,6)
            self.assertNotEqual(la[0],la[3])
            self.assertEqual(lb[0],lb[3])
            self.assertEqual(lc[0],lc[3])
            self.assertEqual(ld[0],ld[3])
            self.assertEqual(b-a,1)
            self.assertEqual(d-c,0)

    def test_reassembly_with_boundary(self):
        rng = Random(303)
        n = 7
        v = {x:tuple(rng.choice((-1,0,1)) for _ in range(3))
             for x in product(range(n),repeat=3)}
        hist = Counter(cards(v,2).values())
        self.assertEqual(recover(hist,2),v)
        flat = {x:(0,0,0) for x in v}
        with self.assertRaises(ValueError):
            recover(Counter(cards(flat,2).values()),2)

    def test_pool_equal_contexts(self):
        rng = Random(408)
        for k in range(3):
            d = 6*k+7
            order = list(range(10))*2
            rng.shuffle(order)
            base = [rng.choice((-1,0,1)) for _ in range(d*len(order))]
            contexts = {i: [rng.choice((-1,0,1)) for _ in range(4*k+1)]
                        for i in set(order)}
            center = [j*d+3*k+3 for j in range(len(order))]
            groups = {}
            for pos,s in zip(center,order):
                base[pos-2*k:pos+2*k+1] = contexts[s]
                key = tuple(base[pos-2*k:pos]+base[pos+1:pos+2*k+1])
                groups.setdefault(key,[]).append(pos)
            pairs = [tuple(w[i:i+2]) for w in groups.values() for i in range(0,len(w)-1,2)]
            self.assertEqual(len(pairs),10)
            def hist(row):
                padded = [-10]*k+row+[-10]*k
                return Counter(tuple(padded[i:i+2*k+1]) for i in range(len(row)))
            first = None
            for _ in range(60):
                row = base.copy()
                for a,b in pairs:
                    bit = rng.choice((0,1))
                    row[a],row[b] = bit,1-bit
                view = hist(row)
                if first is None:
                    first = view
                self.assertEqual(first,view)

    def test_local_residual_when_endpoints_are_small(self):
        n = 5
        rng = Random(500)
        count = 0
        for _ in range(400):
            original = [rng.choice((2,5,6,7)) for _ in range(n-1)]
            changed = original.copy()
            i,j = rng.sample(range(n-1),2)
            changed[i],changed[j] = original[j],original[i]
            for k in (1,2):
                a,v = residual(original,k)
                b,w = residual(changed,k)
                if all(max(v[x],w[x])<=k for x in (i,i+1,j,j+1)):
                    self.assertAlmostEqual(a,b)
                    count += 1
        self.assertGreater(count,100)

    def test_boundary_coset(self):
        # Toy radius-one binary words: every interior single-site change
        # conserves the number of 01 minus the number of 10 transitions.
        def counts(bits):
            return Counter(zip(bits,bits[1:]))
        for ends in product((0,1),repeat=2):
            values = []
            for inside in product((0,1),repeat=5):
                v = counts((ends[0],)+inside+(ends[1],))
                values.append((v[0,1]-v[1,0],sum(v.values())))
            self.assertEqual(set(values),{(ends[1]-ends[0],6)})


if __name__ == "__main__":
    unittest.main()
