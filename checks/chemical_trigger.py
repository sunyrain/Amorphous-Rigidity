"""Independent molecular square checks for CHEMICAL_TRIGGER.md."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import random
import runpy
import unittest

Closure = runpy.run_path(str(Path(__file__).with_name("chemical_closure.py")))
SixForests = Closure['SixForests']
PRIME = 1_000_003


def build(n,wired):
    cells,_,data = Closure['cube'](n, lambda z,d:2, wired)
    root = len(cells)*2
    edges = [(v,u) if u==root else (u,v) for u,v,w in data]
    assert len(edges)==4*n**3+(3 if wired else -3)*n**2
    return root,edges


def oracle(root,edges,wired,chosen):
    graph = SixForests(root+int(wired))
    for i,(u,v) in enumerate(edges):
        graph.put(u,v,3+(-1 if wired else 1)*int(i in chosen))
    active = (graph.rank < 6*root if wired else any(graph.locked(u,v) for u,v in edges))
    return active,graph


def first(n,wired,seed):
    root,edges = build(n,wired)
    order = list(range(len(edges)))
    random.Random(seed).shuffle(order)
    lo,hi = 0,len(edges)
    assert not oracle(root,edges,wired,set())[0]
    assert oracle(root,edges,wired,set(order))[0]
    while hi-lo>1:
        m = (lo+hi)//2
        if oracle(root,edges,wired,set(order[:m]))[0]:
            hi = m
        else:
            lo = m
    S = set(order[:hi])
    g = oracle(root,edges,wired,S)[1]
    a,b = edges[order[lo]]
    A = ({u for u in range(root) if not g.locked(u,root)} if wired else
         {u for u in range(root) if g.locked(u,a)})
    assert a in A or b in A
    return root,edges,S,A,g.rank


def atom_graph(root,edges,wired,S,A):
    # One "outer Ge" identity per cut edge, as in a cropped diamond.
    fixed, touched, arms = set(),set(),defaultdict(list)
    chains = []
    count = root
    for i,(v,w) in enumerate(edges):
        ell = 2 + (1 if wired else -1)*int(i in S)
        segment = list(range(count,count+ell))
        count += ell
        if w == root:
            w = count
            count += 1
            fixed.update((w,segment[-1]))
        else:
            arms[w].append(segment[-1])
        arms[v].append(segment[0])
        if wired and ell==3 and (v in A or w in A):
            touched.add(segment[1])
        chains.append([v]+segment+[w])
    if not wired:
        for u in range(root):
            while len(arms[u])<4:
                chains.append([u,count])
                arms[u].append(count)
                count += 1
    assert all(len(arms[u])==4 for u in range(root))
    for u in A:
        touched.add(u)
        touched.update(arms[u])
    particles = set(range(count))-fixed
    assert len(particles)==5*root+(1 if wired else -1)*len(S)
    if not wired:
        k = min(A)
        fixed.update([k]+arms[k])
    pairs = set()
    for path in chains:
        pairs.update(zip(path,path[1:]))
        pairs.update(zip(path,path[2:]))
    for star in arms.values():
        pairs.update(combinations(star,2))
    return count,particles,fixed,pairs,touched


def atomic_motion(count,particles,fixed,pairs,seed):
    """Sparse exact elimination modulo a prime on actual atomic columns."""
    rng=random.Random(seed)
    xyz=[tuple(rng.randrange(PRIME) for _ in range(3)) for i in range(count)]
    variable=sorted(particles-fixed)
    col={v:3*i for i,v in enumerate(variable)}
    pivot={}
    for i,j in sorted(pairs):
        row={}
        for a,b in ((i,j),(j,i)):
            if a not in col:
                continue
            for d in range(3):
                r=(xyz[a][d]-xyz[b][d])%PRIME
                if r: row[col[a]+d]=r
        while row:
            u=min(row)
            x=row.pop(u)
            if u not in pivot:
                inv=pow(x,-1,PRIME)
                pivot[u]={k:v*inv%PRIME for k,v in row.items()}
                break
            for k,v in pivot[u].items():
                t=(row.get(k,0)-x*v)%PRIME
                if t:row[k]=t
                else:row.pop(k,None)
    cols=3*len(variable)
    free=set(range(cols))-pivot.keys()
    support=set()
    for j in free:
        v=[0]*cols
        v[j]=1
        for i in sorted(pivot,reverse=True):
            v[i]=-sum(v[k]*x for k,x in pivot[i].items())%PRIME
        support.update(variable[i//3] for i,x in enumerate(v) if x)
    return len(free),support


def pivot_by_reversal(n,wired,seed):
    root,edges,S,A,rank=first(n,wired,seed)
    piv={i for i in S if not oracle(root,edges,wired,S-{i})[0]}
    if wired:
        assert piv=={i for i in S if any(v in A for v in edges[i])}
        assert rank==6*root-1
    else:
        assert rank==3*len(edges)+len(S)
        # A vertex is in all tight sets iff deleting it loses the event.
        minimal=set()
        for x in A:
            g=SixForests(root)
            sub=[(u,v) for u,v in edges if x not in (u,v)]
            for i,(u,v) in enumerate(edges):
                if x not in (u,v):
                    g.put(u,v,3+int(i in S))
            if not any(g.locked(u,v) for u,v in sub):
                minimal.add(x)
        assert piv=={i for i in S if set(edges[i])<=minimal}
    return len(S),len(A),len(piv)

def audit(n,wired,seed):
    root,edges,S,A,rank=first(n,wired,seed)
    npts,particles,fixed,pairs,touched=atom_graph(root,edges,wired,S,A)
    dim,moving=atomic_motion(npts,particles,fixed,pairs,seed+777)
    expected=6*root-rank-(0 if wired else 6)
    assert dim==expected
    J=sum(set(edges[i])<=A for i in S)
    B=sum(len(set(edges[i])&A)==1 for i in S)
    assert len(touched)==5*len(A)+(J+B if wired else -J)
    if wired:
        assert dim==1 and moving==touched
    else:
        assert not (moving&touched)
    return len(S),len(A),len(touched),len(particles),dim,len(moving)


class Trigger(unittest.TestCase):
    def test_low_atomic_null_motion(self):
        for n,seed in [(2,9),(2,153),(3,452)]:
            data=audit(n,True,seed)
            self.assertEqual(data[2],data[5])

    def test_high_atomic_block(self):
        for seed in (7,23):
            out=audit(3,False,seed)
            self.assertEqual(out[3]-out[5],out[2])

    def test_last_edge_reversal(self):
        for n,wired,seed in [(2,True,15),(2,True,82),(3,False,50)]:
            changed,_,reversible=pivot_by_reversal(n,wired,seed)
            self.assertTrue(0<reversible<=changed)

    def test_table(self):
        cases = [
            (3,False,7,(70,48,177,200,5,23),57),
            (2,True,9,(36,10,75,116,1,75),25),
            (2,True,153,(36,14,101,116,1,101),31),
            (3,True,452,(79,39,256,349,1,256),61),
        ]
        for n,wired,seed,expected,num in cases:
            self.assertEqual(audit(n,wired,seed),expected)
            self.assertEqual(pivot_by_reversal(n,wired,seed),expected[:2]+(num,))


if __name__=='__main__':
    unittest.main()
