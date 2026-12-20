"""Standard-library checks for the Ge-Se archived cell and stored witnesses.

Use research/gese_md_elastic.py with its C++ helper to replay the actual
modular ranks and the matching integer group bounds, separately from this
independent check of input pairs, shell counts, masks and trial energies.
"""
import csv
import gzip
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1]/'research'/'data'
D=ROOT/'gese_md_elastic'
B={'header':(45042000,45016000,45028000),
   'image':(45042210,45016220,45028420)}
T=10**10
S=10**6
U=10**24


def read(path):
    with path.open() as stream:
        return [{k:int(v) if v.isdecimal() else v for k,v in row.items()}
                for row in csv.DictReader(stream)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def pairs(box):
    # Spatial buckets, with exact integer minimum images, independent of SciPy.
    cap=3_250_000
    shape=[s//cap for s in box]
    buckets=defaultdict(list)
    result=[]
    for j,t in enumerate(read(D/'antipas_ge_se4.csv')):
        assert t['id']==j+1 and t['species']==('Ge' if j<600 else 'Se')
        v=[int(t[k])%s for k,s in zip('xyz',box)]
        index=tuple(a*n//s for a,n,s in zip(v,shape,box))
        for change in product((-1,0,1),repeat=3):
            adjacent=tuple((k+h)%n for k,h,n in zip(index,change,shape))
            for i,u in buckets[adjacent]:
                if any(abs(a-b)>cap and abs(a-b)<s-cap for a,b,s in zip(u,v,box)):
                    continue
                d=tuple((b-a+s//2)%s-s//2 for a,b,s in zip(u,v,box))
                ds=dot(d,d)
                if ds<=cap**2:result.append((ds,i,j,d))
        buckets[index].append((j,v))
    return sorted(result)


def active(i,z,mode):
    if mode=='all':return True
    if mode=='none':return False
    if mode=='ideal':return z==(4 if i<600 else 2)
    if mode in ('Ge','Se'):return (i<600)==(mode=='Ge')
    return (i<600)!=(mode[:2]=='Ge') or z<=int(mode[2:])


def energy(edges,c,up):
    # Use the derivative of (A+B-C)/(2 sqrt(AB)) for the three squared
    # side lengths. Each term is accumulated by integer floor or ceiling.
    terms=[[] for _ in range(len(c))]
    total=0
    for A,i,j,d in edges:
        u=list(sub(c[j],c[i]))
        u[0]+=d[1]*(T//S)
        a=dot(d,u)
        den=A*T*T
        total+=(a*a*U+up*(den-1))//den
        terms[i].append((d,u,A,a))
        terms[j].append((tuple(-x for x in d),tuple(-x for x in u),A,a))
    for t in terms:
        for (x,v,A,a),(y,w,B,b) in combinations(t,2):
            z=sub(x,y)
            C=dot(z,z)
            r=dot(z,sub(v,w))
            g=2*A*B*(a+b-r)-(A+B-C)*(a*B+b*A)
            den=4*(A*B)**3*T*T
            total+=((g*S)**2*U+up*(den-1))//den
    return total


class TestGeSeElastic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bars={k:pairs(v) for k,v in B.items()}
        cls.rmc=read(D/'rmc.csv')

    def identities(self,row):
        self.assertEqual(row['stress'],row['rows']-row['r'])
        self.assertEqual(row['zero_modes'],3*row['n']-3-row['r'])
        self.assertGreaterEqual(row['zero_modes'],3*row['isolated'])
        self.assertEqual(row['ra']-row['r'],row['q'])
        self.assertTrue(0<=row['xy_lower']<=row['off_lower']<=3)
        self.assertTrue(row['off_lower']<=row['dev_lower']<=min(5,row['q'])<=5)
        self.assertLessEqual(row['q'],6)
        if row['cutoff']:
            self.assertTrue(row['last_sq']<=row['cutoff']**2<row['next_sq'])

    def test_counts(self):
        self.assertEqual(sha256((D/'antipas_ge_se4.csv').read_bytes()).hexdigest(),
                         '7336d23e258a77800a990310592d8f4c1bbfa05c39994384bfeded0a8f4fde08')
        self.assertEqual(len(self.rmc),112)
        for row in self.rmc:
            self.identities(row)
            m=row['m']
            a=self.bars[row['box']]
            ds,i,j,_=a[m-1]
            self.assertEqual((ds,a[m][0],i+1,j+1),
                tuple(row[t] for t in ('last_sq','next_sq','last_a','last_b')))
            if m in (3499,3500,3508,3509,3517,3518,3600):
                gap=a[m][0]-ds-15**2
                self.assertTrue(gap>0 and gap**2>4*15**2*ds)
            z=[0]*3000
            for _,i,j,_ in a[:m]:
                z[i]+=1
                z[j]+=1
            self.assertEqual(row['isolated'],z.count(0))
            self.assertEqual(row['wrong'],sum(v!=(4 if i<600 else 2) for i,v in enumerate(z)))
            self.assertEqual(row['rows'],m+sum(v*(v-1)//2 for i,v in enumerate(z)
                                                if active(i,v,row['angle'])))
            if m==3600:
                self.assertEqual(Counter(z[:600]),{1:10,2:60,3:160,4:235,5:107,6:26,7:1,8:1})
                self.assertEqual(Counter(z[600:]),{0:201,1:619,2:736,3:570,4:234,5:33,6:7})

    def test_jumps(self):
        for box in B:
            table={(t['m'],t['angle']):t for t in self.rmc if t['box']==box}
            for m in range(3499,3519):
                row=table[m,'all']
                q=0 if m<3500 else 2 if m<3509 else 5 if m<3518 else 6
                self.assertEqual((row['q'],row['xy_lower'],row['dev_lower']),
                                 (q,int(q>0),min(5,q)))
            for m,r in ((3500,7656),(3509,7675),(3518,7691)):
                self.assertEqual([table[i,'all']['r'] for i in (m-1,m)],[r,r])
            for mode in ('Ge','Se','none','ideal','Ge4','Se2','Se3'):
                self.assertEqual(table[3600,mode]['q'],0)
            for mode in ('all','Ge5','Se4'):
                self.assertEqual(table[3600,mode]['q'],6)
        rows=read(D/'steps.csv')
        self.assertEqual([v['q'] for v in rows],[1,2,3,4,5,5,6])
        a=self.bars['header']
        for t in rows:
            _,i,j,_=a[t['m']-1]
            self.assertEqual((i+1,j+1),(t['i'],t['j']))
            self.assertEqual(t['ra']-t['r'],t['q'])
        bonds={(i+1,j+1) for _,i,j,_ in a[:3517]}
        self.assertTrue({(110,2774),(1331,2774)}<=bonds)

    def test_stored_shear_trials(self):
        # Each threshold is p / 10^9. Check by integer comparisons.
        limits={3500:820,3509:6100,3518:11000,3600:947000,
                3666:1968000,3734:2611000,3954:13325000}
        fields=defaultdict(list)
        with gzip.open(D/'xy_trials.csv.gz','rt') as stream:
            for row in csv.DictReader(stream):
                f=fields[int(row['m'])]
                self.assertEqual(int(row['id']),len(f)+1)
                f.append(tuple(int(row['u'+k]) for k in 'xyz'))
        self.assertEqual(set(limits),set(fields))
        for m,f in fields.items():
            self.assertEqual(len(f),3000)
            e=self.bars['header'][:m]
            hi=energy(e,f,1)
            lo=energy(e,[(0,0,0)]*3000,0)
            self.assertTrue(0<hi*10**9<lo*limits[m],m)

    def test_md(self):
        old={(v['label'],v['frame']):v for v in read(ROOT/'gese_evidence'/'frames.csv')}
        rows=read(D/'md.csv')
        self.assertEqual(len(rows),156)
        expected={'Ge40Se60':{0:14,1:2,3:2,6:1},
                  'Ge50Se50':{6:15},'Ge60Se40':{0:38}}
        for row in rows:
            self.identities(row)
            a=old[row['label'],row['frame']]
            self.assertEqual(a['m'+str(row['cutoff'])],row['m'])
            self.assertEqual(a['w'+str(row['cutoff'])],row['wrong'])
            self.assertEqual((a['n'],a['Ge']),(row['n'],row['Ge']))
            if row['cutoff']==3000:
                self.assertEqual(row['isolated'],a['n0'])
                self.assertEqual(row['q'],0 if row['angle']=='ideal' else 6)
        for k,c in expected.items():
            sub=[r for r in rows if r['label']==k and r['cutoff']==2900]
            self.assertEqual(Counter(r['q'] for r in sub),c)
            self.assertEqual(sum(r['xy_lower'] for r in sub),c.get(6,0))


    def test_rounding_and_topology(self):
        rows=read(D/'md_rounding.csv')
        self.assertEqual(len(rows),186)
        raw={(v['label'],v['frame']):v for v in read(D/'md.csv') if v['cutoff']==2900}
        for v in rows:
            if isinstance(v['cutoff'],int):
                self.identities(v)
                if v['cutoff'] in (2897,2903,2950,2990):
                    key=v['label'],v['cutoff']
                    if key==('Ge60Se40',2903):self.assertEqual(v['q'],0)
                    if v['cutoff'] in (2950,2990) or key==('Ge50Se50',2897):
                        self.assertEqual(v['q'],6)
            else:
                self.assertTrue(v['last_sq']<=5800**2<v['next_sq'])
        geo={(r['frame'],r['cutoff']):r for r in rows if r['label']=='Ge40Se60'}
        intervals=[]
        for f in range(1,20):
            t=[geo[f,2897],geo[f,'inner'],raw['Ge40Se60',f],geo[f,'outer'],geo[f,2903]]
            for attr in ('m','q','xy_lower','off_lower','dev_lower'):
                values=[r[attr] for r in t]
                self.assertEqual(values,sorted(values))
            intervals.append((t[1]['q'],t[3]['q']))
        self.assertEqual(sum(x==y==0 for x,y in intervals),8)
        self.assertEqual(sum(x>0 for x,y in intervals),5)
        self.assertEqual(sum(x==y==6 for x,y in intervals),1)
        self.assertEqual([geo[f,2903]['xy_lower'] for f in (1,5)],[1,0])
        topo=read(D/'topology.csv')
        self.assertEqual(len(topo),66)
        for r in topo:
            if r['label']=='GeSe4':
                if r['m'] in (3499,3500):
                    self.assertEqual((r['components'],r['largest'],r['h']),(273,2555,3))
            else:
                self.assertEqual((r['h'],r['wrapping']),(3,1))
                if r['cutoff']=='inner':self.assertGreaterEqual(r['largest'],3872)
                if r['cutoff']==2903 and r['frame'] in (1,5):
                    self.assertEqual((r['ss'],r['gs'],r['gg']),(0,4723,0))


if __name__=='__main__':unittest.main()
