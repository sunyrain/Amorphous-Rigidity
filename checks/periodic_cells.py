"""Offline checks of explicit fixed-coordination witnesses and scan files."""
from collections import Counter,defaultdict
import csv
from itertools import product
from pathlib import Path
import json
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import periodic_geometry as pg
c=pg.c


class AtomicCells(unittest.TestCase):
    def test_six_edits(self):
        C=c.SPEC
        self.assertEqual(len(C["edges"]),128)
        record=json.loads((c.DATA/"hosts64.json").read_text())
        graph=record['graphs'][0]
        self.assertEqual(graph["frame"],C["source"]["frame"])
        self.assertEqual([e[:5] for e in C["edges"]],graph["edges"])
        self.assertEqual([len(seq) for seq in c.labels()[1]],[e[7] for e in C["edges"]])
        self.assertEqual(C["exchange_pairs"],[[73,25],[90,95]])
        self.assertEqual(sum(k in C['balanced'] for k in map(int,C['exchange'])),2)
        self.assertEqual(len(C["balanced"]),45)
        ge,bonds=c.atom_graph()
        adj=c.adjacency(ge,bonds)
        H=c.trace(ge,adj)
        self.assertEqual(H,Counter({1:105,2:8,3:14,4:11,6:1,7:13}))
        self.assertEqual(c.trace(*self.get_trace_data("000100")),H)
        self.assertEqual(sum(a*max(0,l-2) for l,a in H.items()),105)

    @staticmethod
    def get_trace_data(code):
        ge,bonds=c.atom_graph(*pg.getrules(code))
        return ge,c.adjacency(ge,bonds)

    def test_ge_shells(self):
        p=pg.coordinates("000000")[1]
        ge,bonds=c.atom_graph()
        adj=c.adjacency(ge,bonds)
        fixed=set(ge)|{j for i in ge for j,g in adj[i]}
        for letters in product("012",repeat=3):
            code="".join(letters)+"000"
            s,q=pg.coordinates(code)
            moved={i for i in range(c.N) if p[i]!=q[i]}
            self.assertEqual(len(moved),2*(3-code[:3].count("0")))
            self.assertFalse(fixed&moved)
            G,H=self.get_trace_data(code)
            for i in ge:self.assertEqual(sorted(adj[i]),sorted(H[i]))
        x=pg.coordinates("000100")[1]
        self.assertEqual(p[:76],x[:76])
        self.assertEqual(sum(a!=b for a,b in zip(p,x)),10)
        self.assertEqual(sum(a!=b for a,b in zip(pg.coordinates("111000")[1],
                                               pg.coordinates("222000")[1])),9)

    def test_upper_and_geometry(self):
        total=0
        for code in pg.codes():
            edits,sw=pg.getrules(code)
            ge,bonds=c.atom_graph(edits,sw)
            l,L,nb,g0,g1,s0,s1=pg.check_geometry(pg.coordinates(code),ge,bonds)
            self.assertTrue(2.31999<l<=L<2.40014 and nb>2.91454)
            self.assertTrue(85.76<g0<=g1<124.53 and 75.32<s0<=s1<120.43)
            m,u,f,A,B=c.certificate(edits,sw)
            a=code[:3].count("1")
            v=code[:3].count("2")
            w=code[4:].count("1")
            self.assertEqual(A,1110+3*(a+v))
            self.assertEqual(B-A,min(6,2*v+5*w+6*int(sw)))
            self.assertEqual(f,0 if sw else 6+2*a)
            total+=1
        self.assertEqual(total,216)

    def test_lower_at_second_prime(self):
        for name in ["000000","111000","222000","000100","000011","000010",
                     "200000","212000","112101"]:
            data,geom=pg.check(name,prime=1000000007)
            self.assertEqual(data[6],data[5]-data[4])

    def test_ruled_out_by_radius(self):
        a,b=pg.getrules("111000")
        ge,links=c.atom_graph(a,b)
        bad=pg.coordinates("111000")
        bad[1][59]=bad[1][60]
        with self.assertRaises(AssertionError):pg.check_geometry(bad,ge,links)


class HostScans(unittest.TestCase):
    def test_frames_and_counts(self):
        for n,count,eligible,chosen in [(64,801,307,6),(216,782,85,6),
                                       (512,797,10,6),(1000,689,4,4)]:
            rec=json.loads((c.DATA/f"hosts{n}.json").read_text())
            self.assertEqual((rec['cubic_frames'],rec['eligible'],len(rec['graphs'])),
                             (count,eligible,chosen))
            for g in rec['graphs']:
                edges=g['edges']
                self.assertEqual(len(edges),2*n)
                self.assertEqual(len(set((i,j) for i,j,*a in edges)),2*n)
                self.assertTrue(all(i<j and max(map(abs,t))<=1 for i,j,*t in edges))
                self.assertEqual(Counter(i for e in edges for i in e[:2]),
                                 Counter({i:4 for i in range(n)}))

    def test_ranks_and_strata(self):
        freq=defaultdict(Counter)
        count=0
        for n,expected in [(64,12240),(216,12240),(512,1920),(1000,800)]:
            seen=set()
            with (c.DATA/f"scan{n}.csv").open() as fp:
                for raw in csv.DictReader(fp):
                    a={k:int(v) for k,v in raw.items() if k!="family"}
                    label=raw["family"]
                    key=a["frame"],label,a["x_milli"],a["rep"]
                    self.assertNotIn(key,seen)
                    seen.add(key)
                    self.assertEqual(n,a["n"])
                    self.assertEqual(n+a["d"],a["g"])
                    self.assertEqual(a["m"],10*n-a["b"]+2*a["d"]+a["internal"])
                    self.assertEqual((a["ra"],a["rb"]),(a["ua"],a["ub"]))
                    diff=a["rb"]-a["ra"]
                    self.assertEqual((a["rlo"],a["rhi"]),(diff,diff))
                    self.assertTrue(0<=diff<=6)
                    slot=0 if diff==0 else 2 if diff==6 else 1
                    freq[n,label,a["x_milli"]][slot]+=1
                    count+=1
            self.assertEqual(len(seen),expected)
        self.assertEqual(count,27200)
        for n,f,x,totals in [
            (216,"U",190,[106,10,4]),(216,"U",195,[7,18,95]),
            (512,"U",192,[74,18,28]),(512,"U",193,[36,17,67]),
            (1000,"U",192,[62,5,13]),(1000,"U",193,[26,5,49]),
            (1000,"U",194,[1,3,76]),(512,"D",200,[120,0,0]),
            (512,"DN",200,[0,0,120]),(216,"B",200,[88,17,15]),
            (512,"B",200,[101,7,12]),(1000,"B",200,[67,5,8])]:
            self.assertEqual([freq[n,f,x][i] for i in range(3)],totals)


if __name__=="__main__":
    unittest.main()
