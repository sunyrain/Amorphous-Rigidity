"""Checks of the finite counts used for the multi-scale theorem (88)."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import unittest


def e(i):
    return tuple(int(i==j) for j in range(4))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def monomial(coef, a, b):
    """Expand coef * h^a * (1-2h)^b."""
    return {a+i:coef*comb(b,i)*(-2)**i for i in range(b+1)}


def score_poly(n):
    # direct enumeration up to three exceptions to a favorable sign
    out=Counter()
    for k in range(4):
        for omitted in combinations(range(n),k):
            for vals in product((0,-1),repeat=k):
                w=dict(zip(omitted,vals))
                score=4-k+sum(vals)
                score+=max([0]+[-w.get(i,1)-w.get(i+1,1)
                                  for i in range(0,12,2)])
                if score>0:
                    out.update(monomial(2*score,n-vals.count(0),vals.count(0)))
    return out


class Scales(unittest.TestCase):
    def test_diamond_support_by_induced_subsets(self):
        c=(2,0,0,0)
        v={sub(c,e(i)) for i in range(4)}
        v.update(sub(sub(c,e(i)),e(j)) for i,j in combinations(range(4),2))
        def incidence(x):
            return {(x if sum(x)==0 else sub(x,e(i)),i) for i in range(4)}
        def touch(y):
            return set().union(*(incidence(x) for x in y))
        contact=touch(v)
        self.assertEqual(len(contact),28)
        candidates=[]
        for k in range(1,11):
            for sub_v in combinations(v,k):
                links=touch(sub_v)
                if 6*k-3*len(links)+min(25,len(links))>0:
                    candidates.append((set(sub_v),links))
        self.assertEqual(Counter(len(t)for t,_ in candidates),{9:6,10:1})
        cnt=Counter()
        for omitted in combinations(contact,3):
            neg = contact-set(omitted)
            val={frozenset(t):6*len(t)-3*len(u)+len(neg&u)for t,u in candidates}
            self.assertEqual(max(val.values()),1)
            s=frozenset.intersection(*(k for k,x in val.items() if x==1))
            self.assertEqual(val[s],1)
            cnt[len(s)]+=2
        self.assertEqual(cnt,{9:312,10:6240})
        self.assertEqual(sum(a*b for a,b in cnt.items()),65208)

    def test_rare_local_coefficients(self):
        v=score_poly(28)
        v.update(monomial(36*29,28,1))
        v.update(monomial(36*2,29,0))
        self.assertEqual([v[i]for i in range(25,31)],
                         [6552,-37176,72096,-46716,-2016,0])
        w=score_poly(52)
        self.assertEqual([w[i]for i in range(49,55)],
                         [44200,-258696,510624,-339824,0,0])
        self.assertEqual(2*comb(52,4),541450)

    def test_coarse_box(self):
        sides=(8,6,13,13)
        v={x for x in product(*(range(j)for j in sides))if sum(x)in (17,18)}
        wt=(2,2,4,4)
        inner=[sum(add(x,e(i)) in v for x in v) for i in range(4)]
        self.assertEqual(inner,[455,430,485,485])
        self.assertEqual(len(v),1018)
        b=6*len(v)-sum(a*b for a,b in zip(wt,inner))
        self.assertEqual(b,458)
        self.assertLessEqual(b-5,inner[0])
        self.assertEqual((b-6,b-5),(452,453))

    def test_separated_powers(self):
        for g,a,r,d,j,k in ((2,4,25,48,49,6552),(1500,265,255,452,453,8666)):
            self.assertLess(r,d)
            self.assertLess(d,j)
            self.assertLess(j,3*r)
            m=4*r+5
            self.assertGreater(m+1-3*r,r+1)
            self.assertEqual(F(g*a,(5*g)**2)*F(-k,a),F(-k,25*g))
            for h in (F(1,1000),F(1,100000)):
                for mu in (h,-h,F(0)):
                    x=F(g,5*g-a*mu)
                    self.assertEqual(5*x-1,F(a*mu,5*g-a*mu))
                    self.assertEqual(x-F(1,5),a*mu/F(5*(5*g-a*mu)))


if __name__=='__main__':
    unittest.main()
