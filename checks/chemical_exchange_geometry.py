"""Independent supercell reconstruction and rooted-neighborhood comparison for 89."""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import json
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import diamond_geometry as pure
from research.diamond_defects import guarded_labels

S = 100_000_000
U = S//1000
FILE = Path(__file__).resolve().parents[1]/'research'/'data'/'chemical_exchange_geometry.json'
spec = json.loads(FILE.read_text())
block = ('D6','D6','R6','R6','R5','R5','P','P')
delta = ((0,0,0),(-1,0,0),(0,-1,0),(0,0,-1))


def diff(a,b):
    return a[0]-b[0],a[1]-b[1],a[2]-b[2]


def norm2(a):
    return sum(x*x for x in a)


def shift(z):
    i,j,k=z
    heights = list(range(1,k+1)) if k>=0 else list(range(k+1,1))
    c=1 if k>=0 else -1
    return tuple(i*spec['T1'][a]+j*spec['T2'][a]+c*sum(spec[block[t%8]]['T3'][a] for t in heights)
                 for a in range(3))


def atoms(z):
    m=block[z[2]%8]
    t=shift(z)
    return {k:tuple(x+y for x,y in zip(t,v)) for k,v in spec[m]['positions'].items()}


def bonds(z):
    m=block[z[2]%8]
    if m=='D6':
        for i,j in product(range(2),repeat=2):
            yield frozenset(((z,'A'+str(i)),(z,'S'+str(j))))
    for i,d in enumerate(delta):
        for n in ((1,2,3) if m=='P' else ((int(m[1]) if not i else 1),)):
            prev=z,('A'+str(i%2) if m=='D6' else 'A')
            for k in range(n):
                x=z,f's{i}{n}{k}'
                yield frozenset((prev,x))
                prev=x
            y=tuple(i+j for i,j in zip(z,d))
            yield frozenset((prev,(y,'B')))


def local(hard,rep):
    """Enumerate actual atoms in one guard region, using independent coordinates."""
    labels=guarded_labels(hard)
    off=(1+128*rep,0,0)
    R={}
    selected=set()
    for z in product(range(-5,6),repeat=3):
        t=pure.lattice(z)
        zz=tuple(i+j for i,j in zip(z,off))
        a=(sum(zz),)+tuple(-x for x in zz)
        R[z,'A']=t
        R[z,'B']=tuple(x+pure.D for x in t)
        for i in range(4):
            l=2-labels.get((a,i),0)
            for j,v in enumerate(pure.path('all',i,l)[1:-1]):
                name=(z,f's{i}{l}{j}')
                R[name]=tuple(x+y for x,y in zip(t,v))
                if z==(0,0,0) and i==2:
                    selected.add(name)
    return R,selected


def histograms(hard):
    roots,trips,pairs,more=Counter(),0,Counter(),Counter()
    for rep in (0,1):
        A,F=local(hard,rep)
        choices=pure.path('all',2,1)[1:-1]+pure.path('all',2,3)[1:-1]
        centers=[x for x in A if any(norm2(diff(y,A[x]))<=(6650*U)**2 for y in choices)]
        for a in centers:
            env=[]
            x,y=0,0
            for b in A:
                v=diff(A[b],A[a])
                r=norm2(v)
                if r<=(6640*U)**2:
                    # Include relative cell to allow correlated displacements.
                    env.append((v,diff(b[0],a[0]),b[1][0]=='s'))
                if a[1][0]==b[1][0]=='s':
                    x+=int((6220*U)**2<=r<=(6230*U)**2)
                    y+=int((6640*U)**2<=r<=(6650*U)**2)
            trips+=x*y
            roots[tuple(sorted(env))]+=1
        for a in F:
            for b in A:
                if b[1][0]!='s' or b in F and a>=b:
                    continue
                v=diff(A[b],A[a])
                if norm2(v)<=(12200*U)**2:
                    pairs[v,diff(b[0],a[0])]+=1
                if norm2(v)<=(12210*U)**2:
                    more[v]+=1
    return roots,trips,pairs,more


class ExchangeGeometry(unittest.TestCase):
    def test_supercell(self):
        # Compare every pair in central 8 layers against actual chain incidences.
        fringe=list(product(range(-3,4),range(-3,4),range(-2,10)))
        adjacency=defaultdict(set)
        for z in fringe:
            for edge in bonds(z):
                a,b=edge
                adjacency[a].add(b)
                adjacency[b].add(a)
        coords={z:atoms(z) for z in fringe}
        for k in range(8):
            z=(0,0,k)
            for key,a in coords[z].items():
                nb=set()
                for w,pts in coords.items():
                    if abs(w[2]-k)>2:
                        continue
                    for name,b in pts.items():
                        if z==w:
                            if key==name:
                                continue
                            if key.startswith('s') and name.startswith('s') and key[1]==name[1] and key[2]!=name[2]:
                                continue
                        r=norm2(diff(a,b))
                        if r<(2750*U)**2:
                            nb.add((w,name))
                        else:
                            self.assertGreater(r,(2909*U)**2)
                self.assertEqual(nb,adjacency[z,key])
    def test_pure_coordinates(self):
        p=spec['P']['positions']
        self.assertEqual(spec['P']['T3'],list(pure.lattice((0,0,1))))
        for k,v in pure.labels('all').items():
            name=k[0] if len(k)==1 else 's'+''.join(map(str,k))
            self.assertEqual(diff(p[name],p['A']),v)
    def test_rooted_motifs(self):
        r1,u1,p1,h1=histograms(True)
        r2,u2,p2,h2=histograms(False)
        self.assertTrue(r1)
        self.assertEqual(r1,r2)
        self.assertEqual(u2-u1,1)
        self.assertEqual(p1,p2)
        self.assertFalse(h1-h2)
        self.assertEqual(sum((h2-h1).values()),1)
        print('rooted windows, annular triples, 12.21 pairs',
              sum(r1.values()),(u1,u2),(sum(h1.values()),sum(h2.values())))


if __name__=='__main__':
    unittest.main()
