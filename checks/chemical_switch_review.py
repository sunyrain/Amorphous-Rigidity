"""Independent checks for the local coercivity hypothesis and hole removal.

Integer coordinates are in hundredths of an angstrom. This uses actual
bond axes and squared-distance rows. It never assigns a generic rank by
rounding small singular values.
"""
from collections import deque
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research import chemical_stability_cut as cut


def dot(x, y):
    return sum(a*b for a,b in zip(x,y))


def delta(x, y):
    return tuple(a-b for a,b in zip(x,y))


def cross(x,y):
    a,b,c=x
    d,e,f=y
    return b*f-c*e, c*d-a*f, a*e-b*d


def echelon(rows):
    """Exact Gauss-Jordan elimination and pivot product with signs."""
    A=[list(map(F,row)) for row in rows]
    pivots=[]
    minor=F(1)
    for j in range(len(A[0])):
        i=len(pivots)
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:
            continue
        if k!=i:
            A[k],A[i]=A[i],A[k]
            minor*=-1
        h=A[i][j]
        minor*=h
        A[i]=[v/h for v in A[i]]
        for k in range(len(A)):
            if k==i or not A[k][j]:
                continue
            f=A[k][j]
            A[k]=[a-f*b for a,b in zip(A[k],A[i])]
        pivots.append(j)
    return len(pivots), minor


def motif(t=0):
    return [(0,0,0),(480,0,0),
            (140,191,0),(340,151,117),
            (140,-191,0),(340,-151+t,-117),
            (-140,0,191),(-140,0,-191),
            (620,117,-151),(620,-117,151)]


paths=((0,2,3,1),(0,4,5,1))
bonds={(0,2),(0,4),(1,3),(1,5),(2,3),(4,5),(0,6),(0,7),(1,8),(1,9)}


def axes(points, path):
    return [delta(points[b],points[a])+cross(points[a],points[b])
            for a,b in zip(path,path[1:])]


def squared_graph(points):
    pairs=set(bonds)
    for i in range(len(points)):
        arm=[a+b-i for a,b in bonds if i in (a,b)]
        pairs.update(combinations(sorted(arm),2))
    rows=[]
    for i,j in sorted(pairs):
        d=delta(points[i],points[j])
        row=[0]*(3*len(points))
        row[3*i:3*i+3]=d
        row[3*j:3*j+3]=[-x for x in d]
        rows.append(row)
    return rows


def orient_to_slots(verts):
    """Match incident capacities to distinct inside endpoint slots by BFS."""
    endpoints={}
    weights=(1,2,4,4)
    for v in verts:
        for k,w in enumerate(cut.neighbors(v)):
            key=tuple(sorted((v,w)))
            endpoints[key]=(weights[k],tuple(x for x in key if x in verts))
    rows=[]
    for key in sorted(endpoints):
        weight,vertices=endpoints[key]
        rows.extend([tuple((v,k) for v in vertices for k in range(6))]*weight)
    owner={}
    slot={}
    for root in range(len(rows)):
        todo=deque([root])
        links={}
        used={root}
        while todo:
            i=todo.popleft()
            for a in rows[i]:
                if a not in owner:
                    while True:
                        owner[a]=i
                        prev=slot.get(i)
                        slot[i]=a
                        if i==root:
                            break
                        i,a=links[i],prev
                    todo.clear()
                    break
                j=owner[a]
                if j not in used:
                    used.add(j)
                    links[j]=i
                    todo.append(j)
    assert len(set(slot.values()))==len(owner)==len(slot)
    assert all(a in rows[i] and owner[a]==i for i,a in slot.items())
    return len(rows),len(owner)


class LocalCoercivity(unittest.TestCase):
    def test_real_geometry(self):
        for t in (-1,0,1):
            pts=motif(t)
            for i,j in combinations(range(len(pts)),2):
                u=delta(pts[i],pts[j])
                d=dot(u,u)
                self.assertEqual((i,j) in bonds,d<275**2)
                if (i,j) in bonds:
                    self.assertLess(234**2,d)
                    self.assertLess(d,238**2)
                else:
                    self.assertGreater(d,380**2)
            for i in range(len(pts)):
                neighbors=[a+b-i for a,b in bonds if i in (a,b)]
                for j,k in combinations(neighbors,2):
                    x=delta(pts[j],pts[i])
                    y=delta(pts[k],pts[i])
                    self.assertLess(dot(x,y),0)
                    self.assertLess(4*dot(x,y)**2,dot(x,x)*dot(y,y))

    def test_axes_and_actual_rows(self):
        for t in (-1,0,1,F(1,10**12),F(1,10**30)):
            pts=motif(t)
            first,second=[axes(pts,path) for path in paths]
            self.assertEqual(echelon(first)[0],3)
            self.assertEqual(echelon(second)[0],3)
            rank,minor=echelon(first+second)
            self.assertEqual(rank,5+int(bool(t)))
            if t:
                self.assertEqual(minor/t,-5339892340613376000)
            self.assertEqual(echelon(squared_graph(pts))[0],23+int(bool(t)))

    def test_one_wide_band_at_equality(self):
        # This finite set consumes exactly all incident capacities.
        verts=cut.cluster(3,18,6,6)
        info=cut.measure(verts)
        self.assertEqual(info['inside']+info['cut'],6*len(verts))
        self.assertEqual(info['cut'],len(verts))
        self.assertEqual(info['marks'],248)
        # The separate 255-mark motif has one fewer capacity than columns.
        second=cut.measure(cut.cluster(4,19,7,3))
        self.assertEqual(second['pinned_deficit'],1)

    def test_incident_assignments(self):
        self.assertEqual(orient_to_slots(cut.cluster(3,18,6,6)),(2244,2244))
        self.assertEqual(orient_to_slots(cut.cluster(4,19,7,3)),(2471,2471))

    def test_equality_deletion(self):
        # Smaller independent analogue with two velocity columns per point.
        # Exhaust all simple four-point graphs with prescribed outside counts.
        n=4
        allset=(1<<n)-1
        links=[(1<<a)|(1<<b) for a,b in combinations(range(n),2)]
        checked=0
        for flags in product((0,1),repeat=len(links)):
            kept=[e for e,f in zip(links,flags) if f]
            inside=[sum(e & mask == e for e in kept) for mask in range(1<<n)]
            if any(inside[mask]>=2*(bin(mask).count('1')-1)
                   for mask in range(1,1<<n) if mask & (mask-1)):
                continue
            for outside in product(range(4),repeat=n):
                D=[len(kept)-inside[allset ^ mask]+
                   sum(c-2 for j,c in enumerate(outside) if mask>>j&1)
                   for mask in range(1<<n)]
                if min(D)<0:
                    continue
                hole=0
                for mask,v in enumerate(D):
                    if not v:
                        hole|=mask
                if not hole or hole==allset:
                    continue
                checked+=1
                self.assertEqual(D[hole],0)
                for mask in range(1<<n):
                    self.assertGreaterEqual(D[mask],D[mask|hole])
                    if mask & ~hole:
                        self.assertGreater(D[mask|hole],0)
                    if mask & ~hole == 0:
                        incident=inside[mask]+sum(bool(e&mask) and bool(e&~hole)
                                                   for e in kept)
                        incident+=sum(c for j,c in enumerate(outside)
                                      if mask>>j&1)
                        self.assertLessEqual(incident,2*bin(mask).count('1'))
        self.assertGreater(checked,100)

if __name__=='__main__':
    unittest.main()
