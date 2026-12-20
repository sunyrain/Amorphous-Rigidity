"""Finite checks for CHEMICAL_SUBCRITICAL_SCALE.md."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import product, combinations
from math import exp
import unittest


def rooted_groups(parent, marked, threshold):
    waiting = defaultdict(list)
    groups = []
    for v in reversed(range(len(parent))):
        bags = waiting[v] + [(set(), {(v, j)}) for j in range(marked[v])]
        edges, tokens = set(), set()
        for ee, tt in bags:
            assert not ee & edges and not tt & tokens
            edges |= ee
            tokens |= tt
            if len(tokens) >= threshold:
                groups.append((v, edges, tokens))
                edges, tokens = set(), set()
        if v and tokens:
            waiting[parent[v]].append((edges | {v}, tokens))
    return groups, tokens


def path_edges(parent, node, ancestor):
    used = set()
    while node != ancestor:
        assert node != 0
        used.add(node)
        node = parent[node]
    return used


def distances(labels, edges, goals):
    graph = defaultdict(set)
    for a, b in edges:
        graph[labels[a]].add(labels[b])
        graph[labels[b]].add(labels[a])
    d = {labels[i]: 0 for i in goals}
    q = deque(d)
    while q:
        v = q.popleft()
        for y in graph[v]:
            if y not in d:
                d[y] = d[v]+1
                q.append(y)
    return [d[l] for l in labels]


def partitions(n):
    if n == 0:
        yield ()
        return
    for old in partitions(n-1):
        for c in range(max(old, default=-1)+2):
            yield old+(c,)


def rank_labels(n, edges, weights):
    def score(l):
        k = len(set(l))
        return (6*(n-k)+sum(w for (i,j),w in zip(edges,weights) if l[i] != l[j]),
                k)
    labels = min(partitions(n), key=score)
    return score(labels)[0], labels


class ScaleChecks(unittest.TestCase):
    def test_bucket_accounting(self):
        n = 6
        for parents in product(*(range(i) for i in range(1,n))):
            par = (-1,)+parents
            for marks in product((0,1,4), repeat=4):
                m = (1,2)+marks
                for threshold in (2,3,5):
                    groups, rest = rooted_groups(par, m, threshold)
                    edges, tokens = set(), set(rest)
                    self.assertLess(len(rest),threshold)
                    for root, ee, tt in groups:
                        self.assertTrue(threshold <= len(tt) < 2*threshold)
                        self.assertTrue(not ee & edges and not tt & tokens)
                        for v,j in tt:
                            self.assertTrue(path_edges(par,v,root) <= ee)
                        edges |= ee
                        tokens |= tt
                    self.assertEqual(tokens,{(v,j) for v,count in enumerate(m)
                                             for j in range(count)})

    def test_independent_bucket_success(self):
        par = (-1,0,0,1,1,1,2,2,2)
        groups, _ = rooted_groups(par,(0,0,0,1,2,3,1,2,3),3)
        D = 2
        for p in (F(1,3),F(2,3)):
            fail = F(0)
            hit = [F(0)]*len(groups)
            for mask in range(1 << (len(par)-1)):
                opened = {i+1 for i in range(len(par)-1) if mask & (1<<i)}
                prob = p**len(opened)*(1-p)**(len(par)-1-len(opened))
                successes = []
                for k,(root,ee,tt) in enumerate(groups):
                    count = sum(path_edges(par,v,root) <= opened for v,j in tt)
                    ok = count >= len(tt)*p**D/2
                    hit[k] += prob*ok
                    successes.append(ok)
                fail += prob*int(not any(successes))
            prod = F(1)
            for h in hit:
                self.assertGreaterEqual(h,p**D/2)
                prod *= 1-h
            self.assertEqual(fail,prod)
            self.assertLessEqual(float(fail),exp(-len(groups)*float(p**D)/2))

    def test_roots_after_splitting(self):
        n = 5
        edges = [(i,i+1) for i in range(n-1)]+[(0,3),(1,4)]
        changes = 0
        for old in partitions(n):
            d0 = distances(old,edges,{0})
            for new in partitions(n):
                fragments = {j:{new[i] for i in range(n) if old[i]==j} for j in set(old)}
                extra = sum(len(h)-1 for h in fragments.values())
                starts = {0} | {i for i in range(n) if len(fragments[old[i]])>1}
                self.assertLessEqual(len({new[i] for i in starts}),1+2*extra)
                d1 = distances(new,edges,starts)
                self.assertTrue(all(a<=b for a,b in zip(d1,d0)))
                if max(distances(new,edges,{0}))>max(d0):
                    changes += 1
        self.assertGreater(changes,0)

    def test_total_missing_rank(self):
        edges = list(combinations(range(4),2))
        candidates = [w for w in product((2,4,6), repeat=len(edges))
                      if sum(w) in (16,18,20,22,24)]
        labels = {w:rank_labels(4,edges,w)[1] for w in candidates}
        saved = {}
        for old in candidates[::4]:
            parts = labels[old]
            for new in candidates[::3]:
                overhead = 0
                for k in set(parts):
                    group = tuple(i for i in range(4) if parts[i]==k)
                    if (new,group) not in saved:
                        internal = [i for i,(a,b) in enumerate(edges) if a in group and b in group]
                        local = [(group.index(edges[i][0]),group.index(edges[i][1])) for i in internal]
                        rank, _ = rank_labels(len(group),local,[new[i] for i in internal])
                        saved[new,group] = 6*(len(group)-1)-rank
                    overhead += saved[new,group]
                self.assertLessEqual(overhead,sum(max(0,a-b) for a,b in zip(old,new)))

    def test_exponents(self):
        self.assertEqual(1-F(1,16)-F(1,32),F(29,32))
        self.assertGreater(F(29,32),F(1,4))
        self.assertGreater(F(5,2)-F(1,32),2)
        self.assertGreater(2-F(1,4),F(3,2))
        self.assertLess(3-8*F(3,4),0)
        self.assertLess(3*(8-1)-40,0)


if __name__ == "__main__":
    unittest.main()
