"""Independent finite checks for the stochastic chain model in ENSEMBLE.md."""
import importlib.util
import itertools as it
from collections import Counter, deque
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from random import Random
import unittest

try:
    from .selenium import Molecule, partitions
except ImportError:
    from selenium import Molecule, partitions


def local_module(name):
    path=Path(__file__).resolve().parents[1]/"research"/(name+".py")
    spec=importlib.util.spec_from_file_location("ensemble_"+name,path)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


model=local_module("chain_ensemble")


def partition_score(parts,edges):
    return sum(sum(w for i,j,w in edges if i in block and j in block)
               -6*(len(block)-1) for block in parts)


def allocation(n,edges,capacities):
    source=n+len(edges)
    sink=source+1
    graph=[Counter() for i in range(sink+1)]
    for r,(i,j,w) in enumerate(edges,n):
        graph[source][r]=w
        graph[r][i]=4
        graph[r][j]=4
    for i,c in enumerate(capacities):
        graph[i][sink]=c
    total=0
    while True:
        q=deque([source])
        prev={source:None}
        while q and sink not in prev:
            u=q.popleft()
            for v,c in graph[u].items():
                if c>0 and v not in prev:
                    prev[v]=u
                    q.append(v)
        if sink not in prev:
            return total
        v=sink
        while prev[v] is not None:
            u=prev[v]
            graph[u][v]-=1
            graph[v][u]+=1
            v=u
        total+=1


def molecule(lengths):
    m=Molecule()
    arms=[]
    nodes=[]
    for i in range(5):
        a=m.ge()
        nodes.append(a)
        b=m.ge() if i<2 else a
        if b!=a:
            m.chains.extend([(a,b,1),(a,b,1)])
        arms.append([a,a,b,b])
    edges=[]
    for (i,j),l in zip(it.combinations(range(5),2),lengths):
        m.chains.append((arms[i].pop(),arms[j].pop(),l))
        edges.append((i,j,max(5-l,0)))
    return m,edges,nodes


class Ensemble(unittest.TestCase):
    def test_atom_partition_and_rigid_pair_probes(self):
        rng=Random(329)
        mixtures=([1]*10,[2]*10,[4]*10,[1,1,5,5,1,5,5,5,5,5],
                  *[[rng.randint(1,7) for _ in range(10)] for _ in range(4)])
        for i,ls in enumerate(mixtures):
            m,edges,nodes=molecule(ls)
            self.assertEqual(Counter(map(len,m.neighbors()))[4],7)
            options=[(partition_score(p,edges),p) for p in partitions(tuple(range(5)))]
            score=max(v for v,p in options)
            optimal=[p for v,p in options if v==score]
            coarsest=min(optimal,key=len)
            self.assertTrue(all(any(set(block)<=set(t) for t in coarsest)
                                for p in optimal for block in p))
            *_,F,S=m.measures(seed=400+i)
            self.assertEqual(S,score+4)
            for a,b in it.combinations(range(5),2):
                m.chains.append((nodes[a],nodes[b],4))
                *_,Fnew,Snew=m.measures(seed=400+i)
                m.chains.pop()
                together=any(a in t and b in t for t in coarsest)
                # Ge valence increased by one at both probe endpoints, so
                # the old self-stress correction does not apply to Snew.
                self.assertEqual(F-Fnew,1-int(together))

    def test_flow_and_subset_duality(self):
        r=Random(193)
        for n in range(5,10):
            for _ in range(12):
                edges=[(i,(i+j)%n,r.randrange(5)) for i in range(n) for j in (1,2)]
                capacities=[r.randint(5,7) for _ in range(n)]
                best=max(sum(w for i,j,w in edges if (s>>i)&(s>>j)&1)
                         -sum(c for i,c in enumerate(capacities) if s>>i & 1)
                         for s in range(1<<n))
                self.assertEqual(best,sum(w for i,j,w in edges)-allocation(n,edges,capacities))

    def test_exact_chain_composition(self):
        # Exhaust all positive compositions, including nonuniform short-chain bias.
        for b in (Q(1),Q(143,49),Q(559,245)):
            for n in (4,6):
                for B in (n+2,n+6,n+9):
                    counts=Counter()
                    for cuts in it.combinations(range(1,B),n-1):
                        lengths=[v-u for u,v in zip((0,)+cuts,cuts+(B,))]
                        k=sum(l>1 for l in lengths)
                        counts[k]+=b**(n-k)
                    for k,c in counts.items():
                        self.assertEqual(c,comb(n,k)*comb(B-n-1,k-1)*b**(n-k))
                        if k+1 in counts:
                            self.assertEqual(counts[k+1]/c,(n-k)*(B-n-k)/(b*k*(k+1)))

    def test_rde_independent_tuples(self):
        p,b=Q(7,20),Q(143,49)
        w=model.weight_law(p,b)
        a=tuple(model.S*t//100 for t in (72,60,50,41))
        v=[Q(i,model.S) for i in model.pmf(a)]
        tail=[Q(0)]*4
        val=penalty=Q(0)
        for seq in it.product(range(5),repeat=4):
            i,j,k,l=seq
            mass=v[i]*v[j]*v[k]
            c=max(0,6-i-j-k)
            val+=mass*v[l]*max(0,i+j+k+l-6)
            penalty+=mass*v[l]*2*max(0,l-c)
            y=max(0,l-c)
            for h in range(y):
                tail[h]+=mass*model.law_real(w)[l]
        lo,hi,V,R=model.evaluate(a,w)
        self.assertTrue(all(u<=v*model.S<=w for u,v,w in zip(lo,tail,hi)))
        self.assertEqual((val,penalty),(Q(V,model.S**4),Q(R,model.S**4)))

    def test_short_chain_and_dimers_shared_histogram(self):
        A,B=model.CASES[-2:]
        a,b=[model.histogram(Q(7,20),model.bias(phi,q20),phi) for n,phi,q20 in (A,B)]
        self.assertEqual(a,b)
        self.assertEqual(a[0],Q(13,20))
        self.assertEqual(sum(a),1)
        self.assertEqual(a[-1],Q(7,20)*Q(13,20)**4)
        self.assertEqual(a[1],Q(7,20)**2)
        x=Q(1,5)
        for n,phi,q20 in model.CASES:
            if q20:
                self.assertEqual(model.composition(1-2*q20,model.bias(phi,q20),phi),x)

    def test_threshold_and_density_certificates(self):
        expected=['0.192666511759','0.206068097039','0.162792047918',
                  '0.186178729211','0.186963945774','0.202118685427']
        for b in model.BRACKETS:
            nodes,positive,visits,J,lo,hi=model.certify_threshold(b)
            self.assertGreater(positive,0)
            self.assertLess(J,Q(9,10))
            self.assertGreater(lo,Q(865,1000))
            self.assertLess(lo,hi)
        for (n,phi,q20),target in zip(model.CASES,expected):
            b=model.bias(phi,q20)
            for p in model.bracket(b):
                self.assertLess(abs(model.composition(p,b,phi)-Q(target)),Q(1,10**12))
            lo,hi=model.x20_densities(phi,q20)
            self.assertGreaterEqual(lo,Q(4,5)*phi)
            self.assertLess(hi-lo,Q(1,10**14))
            if n in ("D","B"):
                self.assertEqual(hi,Q(4,5)*phi)
            if n=="U":
                self.assertGreater(lo,Q(1,40))

    def test_empirical_scope(self):
        data=local_module('gese9').NMR
        for n,phi,q in model.CASES:
            b=model.bias(phi,q)
            agreements=[]
            for ge,_,_,_,milli in data[1:]:
                u,v=model.predicted_q(Q(ge,100),b,phi)
                agreements.append(max(abs(u-Q(milli,1000)),abs(v-Q(milli,1000)))<Q(1,20))
            self.assertEqual(all(agreements),q is not None)
            if n in ('D','DN','B'):
                with self.assertRaises(ValueError):
                    model.predicted_q(Q(1,20),b,phi)
            if n=='A':
                self.assertGreater(model.predicted_q(Q(1,20),b,phi)[0],Q('.835'))

    def test_all_full_edges_capacity_certificate(self):
        a=model.no_full_only_giant()
        self.assertLess(a,Q(91,10000))
        for b in model.BRACKETS:
            self.assertLess(model.law_real(model.weight_law(model.window(b)[1],b))[4],Q(5,8))

    def test_joint_long_chain_tails_and_negative_covariance(self):
        for J in range(5,15):
            for k in range(2,min(J,6)):
                values=[list(v-u for u,v in zip((0,)+cuts,cuts+(J,)))
                        for cuts in it.combinations(range(1,J),k-1)]
                for r in range(1,J-k+2):
                    p=Q(sum(v[0]>=r for v in values),len(values))
                    b=Q(sum(v[0]>=r and v[1]>=r for v in values),len(values))
                    self.assertEqual(p,Q(comb(J-r,k-1),comb(J-1,k-1)))
                    self.assertEqual(b,Q(comb(max(0,J-2*r+1),k-1),comb(J-1,k-1)))
                    self.assertLessEqual(b,p*p)

    def test_aggregated_histogram_ratio(self):
        def counts(B,m):
            c=Counter()
            for cuts in it.combinations(range(1,B),m-1):
                ls=tuple(v-u for u,v in zip((0,)+cuts,cuts+(B,)))
                c[tuple(ls.count(k) for k in range(1,5))]+=1
            return c
        m=5
        B=19
        old=counts(B,m)
        new=counts(B+1,m)
        for bins,numb in old.items():
            k=m-sum(bins)
            if k:
                E=B-5*k-sum(j*u for j,u in enumerate(bins,1))
                self.assertEqual(Q(new[bins],numb),Q(E+k,E+1))

    def test_tail_edits_and_counts(self):
        rng=Random(603)
        for _ in range(90):
            X,Y=(sorted(rng.randint(1,13) for j in range(35)) for _ in range(2))
            a=sum(abs(i-j) for i,j in zip(X,Y))
            b=sum(abs(sum(i>=r for i in X)-sum(i>=r for i in Y)) for r in range(1,14))
            self.assertEqual(a,b)
            self.assertLessEqual(sum(abs(max(5-i,0)-max(5-j,0)) for i,j in zip(X,Y)),a)

    def test_entropy_inequalities(self):
        a,b=model.pair_certificates()
        self.assertLess(a,Q('-0.00000067'))
        self.assertLess(b,Q('-0.0023'))

    def test_pairing_generating_polynomial(self):
        # Count all ordered colour-stub permutations for two, four and six pairs.
        h=Q(7,5)
        for m in (2,4,6):
            for s in range(2*m+1):
                total=Q(0)
                for inds in it.combinations(range(2*m),s):
                    k=sum(2*i in inds and 2*i+1 in inds for i in range(m))
                    total+=h**k
                poly=[1]
                for i in range(m):
                    poly=model.conv(poly,[1,2,h])
                self.assertEqual(total,poly[s])


if __name__=="__main__":
    unittest.main()
