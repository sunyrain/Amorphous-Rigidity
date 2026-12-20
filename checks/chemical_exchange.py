"""Finite inputs to Theorem 89. No large-size constants are fitted here."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research.diamond_defects import guarded_labels,switch_labels


def distribution(t):
    u = t//1
    f = t-u
    return {k:p for k,p in ((u,1-f),(u+1,f)) if p}


def spec(pure):
    if pure:
        return (2,2,2,2), (3,3,3,3), (3,3,3,3)
    return (6,1,1,1), (0,4,3,5), (0,4,5,3)


def all_points(dims):
    return product(*(range(n)for n in dims))


def concentration(dims,r):
    """Exact prefix averaging. One arbitrary signed unit per packet."""
    starts=tuple((D-r)//2 for D in dims)
    obs={x:F(int(all(y<=u<y+r for u,y in zip(x,starts))),r**3)
         for x in all_points(dims)}
    flux=defaultdict(F)
    original=obs.copy()
    peaks=[]
    for i in (0,2,1):
        peak=F()
        for v in obs:
            if v[i]:continue
            line=[v[:i]+(j,)+v[i+1:] for j in range(dims[i])]
            mu=sum(obs[x]for x in line)/dims[i]
            s=F()
            for x,y in zip(line,line[1:]):
                s+=obs[x]-mu
                if i==2 and s:assert starts[1]<=v[1]<starts[1]+r
                peak=max(peak,abs(s))
                flux[x,y]+=s
                flux[y,x]-=s
            for x in line:obs[x]=mu
        peaks.append(peak)
    div=Counter()
    for (u,v),b in flux.items():
        assert sum(abs(x-y)for x,y in zip(u,v))==1
        div[u]+=b
    assert len(set(obs.values()))==1
    assert sum(obs.values())==1
    assert all(div[x]==original[x]-obs[x] for x in obs)
    return peaks


class Exchange(unittest.TestCase):
    def test_cell_and_interfaces(self):
        def chart(v):
            return v[0],v[2],sum(v)
        z=(2,5,9)
        y=chart(z)
        steps=[]
        for i in range(4):
            q=tuple(x+int(j==1)-int(j==i) for j,x in enumerate(z,1))
            steps.append(tuple(a-b for a,b in zip(chart(q),y)))
        self.assertEqual(steps,[(1,0,1),(0,0,0),(1,0,0),(1,-1,0)])
        for a,b in product((0,1),repeat=2):
            l,x,y = spec(a)
            self.assertEqual(sum(x),12)
            self.assertEqual(sum(y[:3])+spec(b)[2][3],12)
            self.assertEqual(tuple(u+v for u,v in zip(x,y)),
                             tuple(2*max(5-t,0)for t in l))
            self.assertTrue(all(min(u,v)>=3 or u==v==0 for u,v in zip(x,y)))
        for n in (2,3,6):
            points=set(all_points((n,)*3))
            seen=set()
            stack=[(0,0,0)]
            while stack:
                a=stack.pop()
                if a in seen or a not in points:continue
                seen.add(a)
                stack.extend(tuple(x+k*y for x,y in zip(a,b))
                             for k in (1,-1)for b in steps)
            self.assertEqual(points,seen)

    def test_chemical_histogram(self):
        base=Counter({1:40})
        for count,l in [(40,(6,1,1,1)),(49,(5,1,1,1)),(1,(2,2,2,2))]:
            for i in l:base[i]+=count
        self.assertEqual(base,{1:307,2:4,5:49,6:40})
        for read,num in ((switch_labels,49),(guarded_labels,95)):
            H,S=read(True),read(False)
            self.assertEqual(H.keys(),S.keys())
            self.assertEqual(sum(y!=S[k]for k,y in H.items()),2)
            def histogram(w):
                return Counter((i,y) for (z,i),y in w.items())
            self.assertEqual(histogram(H),histogram(S))
            self.assertEqual(Counter(H.values()),{-1:num,1:num})
            for V in (20**3,10000**3):
                for k in range(-2,3):
                    n=Counter({i:j*V for i,j in base.items()})
                    for y in [*H.values(),*([1 if k>0 else -1]*abs(k))]:
                        n[2]-=1
                        n[2-y]+=1
                    self.assertEqual(sum(n.values()),400*V)
                    s=sum(t*v for t,v in n.items())
                    self.assertEqual(s,800*V-k)
                    self.assertEqual(sum(max(t-5,0)*v for t,v in n.items()),40*V)
                    self.assertEqual(sum(n[i]*max(5-i,0)for i in n)-4*40*V,1080*V+k)
                    if k==0:
                        q=F(sum(max(t-2,0)*v for t,v in n.items()),s)
                        c=F(n[1]-40*V,s)
                        self.assertEqual(q,F(307*V+num,s))
                        for x,m in zip((q,c,1-q-c),(36,38,26)):
                            self.assertLess(abs(x-F(m,100)),F(1,20))

    def test_transport(self):
        for L,r in [(6,2),(9,3)]:
            v=concentration((L,5*L,L),r)
            for a,b in zip(v,(r*r,L*r,L*L)):
                self.assertLessEqual(a,F(1,b))

    def test_exact_sign_and_rank(self):
        for i in range(-52,53):
            t=F(i,26)
            law=distribution(t)
            self.assertEqual(sum(law.values()),1)
            self.assertEqual(sum(k*p for k,p in law.items()),t)
            for sig in (1,-1):
                la,rho = int(sig>0),int(sig<0)
                self.assertTrue(all((k+sig)*(t+sig)>=0 for k in law))
                self.assertEqual(sum(p for k,p in law.items()if k+sig),min(1,abs(t+sig)))
                self.assertEqual(sum(max(0,k+sig)*p for k,p in law.items()),max(0,t+sig))
                for g,r in ((200,40),(2,0)):
                    V=10000**3
                    N=5*g*V-t
                    x=g*V/N
                    xc=F(g*V,5*g*V+sig)
                    self.assertEqual((x>xc,x==xc),(t+sig>0,t+sig==0))
                    ff=(r*V+la+max(0,-t-sig))/N
                    ss=(r*V+rho+max(0,t+sig))/N
                    self.assertEqual(ss-ff,5*x-1)
                    if not t:self.assertEqual(ff,F(r*V+1,5*g*V))


if __name__=='__main__':
    unittest.main()
