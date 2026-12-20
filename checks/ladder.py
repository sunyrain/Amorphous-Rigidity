"""Open and closed double rails with all distance, angle and count checks."""
from fractions import Fraction as Q
from itertools import combinations,product
import unittest, random
try:
    from .ribbon import U,Arm,plus,times,mm,check_gap
    from .selenium import rank
except ImportError:
    from ribbon import U,Arm,plus,times,mm,check_gap
    from selenium import rank
from collections import Counter
def ladder(modes,R,coef=None):
    w=64*len(modes)
    xx=[0]
    ports=[64*p+30 for p in range(len(modes))]
    for i in range(w-1):
        xx.append(xx[-1]+(4 if i in ports and modes[ports.index(i)][0] else 2))
    g=Arm()
    dist=Counter()
    def P(i,j):
        return (xx[i],2*j,0)
    def ext(a,d,b):
        g.walk(a,d,b)
        dist[len(d)-1]+=1
    def hub(j,sgn):
        for i in range(w):
            for v in range(4):g.point(P(i,j-sgn*v),"Ge")
        for i in range(w):
            for v in range(4):
                k=j-sgn*v
                if i<w-1:
                    ext(P(i,k),[0,1]*((xx[i+1]-xx[i])//2),P(i+1,k))
                if v<3:
                    ext(P(i,min(k,k-sgn)),[2,3],P(i,max(k,k-sgn)))
                if i in [0,w-1] and v%2==0:
                    t=int(i==0)
                    ext(P(i,min(k,k-sgn)),[t,3,2,t],P(i,max(k,k-sgn)))
            if i%2==0:
                for k,t in [(j,2 if sgn==1 else 3),(j-sgn*3,3 if sgn==1 else 2)]:
                    if k==j and i in ports:continue
                    path=[t,1,0,t] if xx[i+1]-xx[i]==2 else [t,t^1,t,1,0,1,0,t,t^1,t]
                    ext(P(i,k),path,P(i+1,k))
    hub(0,1)
    hub(R+1,-1)
    for p,(wide,off) in enumerate(modes):
        i=ports[p]
        rows=[j for j in range(1,R+1) if not(off and j in (R//2,R//2+1))]
        for j in rows:
            g.point(P(i,j),"Ge")
            g.point(P(i+1,j),"Ge")
            ext(P(i,j),[0,1]*(1+wide),P(i+1,j))
        for r,s in zip([0]+rows,rows+[R+1]):
            for k in (i,i+1):
                ext(P(k,r),[2,3]*(s-r),P(k,s))
        for j in rows[::2]:
            for k,t in [(i,1),(i+1,0)]:
                lng=3 if wide or j in (1,R-1) else (coef or (lambda p,j,k:5))(p,j,k)
                if lng==3:
                    a=[t,3,2,t]
                elif lng==5:
                    a=[t,t^1,2,3,t^1,t]
                else:
                    assert lng>=7 and (lng-3)%4==0
                    n=(lng-3)//4
                    a=[t]+[t^1,t]*n+[3,2]+[t,t^1]*n+[t]
                ext(P(k,j),a,P(k,j+1))
    return g,dist

def ledger(R,h,e,inactive,p):
    N=R*e-2*inactive
    g=512*e+2*N
    opt=(1-p)*(N-4*e)
    nums={1:(898-8*p)*e-4*h+(3-p)*N-2*inactive,
          3:(130+2*p)*e+4*h+2*p*N,
          5:2*inactive,9:2*p*e}
    return g,nums,opt


def labels(R,h,e,off,x,q):
    N=R*e-2*off
    g=512*e+2*N
    p=(898*e-4*h+3*N-2*off-4*g*q)/(8*e+N)
    assert 0<p<1
    return p


def composition(R,h,e,off,x,p):
    g,nums,opt=ledger(R,h,e,off,p)
    b5=sum(l*r for l,r in nums.items())+5*opt
    assert b5==(1268+36*p)*e+8*h+8*N_rows(R,e,off)+8*off
    change=g*(1/x-1)-b5
    L=5+change/opt
    if change<0:
        nums[3]+=-change/2
        nums[5]+=opt+change/2
        nums[7]=0
    else:
        nums[7]=change/2
        nums[5]+=opt-change/2
    return g,nums,L


def N_rows(R,e,off):
    return R*e-2*off


def leaf_rank(n,wide):
    # Modified network with the input row fixed. Pin its stars in the
    # square graph and check rank of all remaining (physical) velocities.
    G=Arm()
    def P(k,j):return (k*(2+2*wide),2*j,0)
    for j in range(n+1):
        for k in range(2):
            G.point(P(k,j),'Ge')
    for j in range(1,n+1):
        G.walk(P(0,j),[0,1]*(1+wide),P(1,j))
        for i in [0,1]: G.walk(P(i,j-1),[2,3],P(i,j))
        if wide and j%2==1:
            for i,t in [(0,1),(1,0)]:G.walk(P(i,j),[t,3,2,t],P(i,j+1))
    fixed=set()
    for i in (0,1):
        fixed.add(P(i,0))
        fixed.update(G.e[P(i,0)])
    free=sorted(set(G.s)-fixed)
    rng=random.Random(809+wide+n)
    xyz={q:tuple(rng.randrange(1,6000) for _ in range(3)) for q in sorted(G.s)}
    ed={tuple(sorted((i,j))) for i,nb in G.e.items() for j in nb}
    for nb in G.e.values():
        ed.update(combinations(sorted(nb),2))
    idx={p:i for i,p in enumerate(free)}
    rows=[]
    for a,b in ed:
        rows.append({3*idx[k]+j:sign*(xyz[a][j]-xyz[b][j])
                     for k,sign in [(a,1),(b,-1)] if k in idx for j in range(3)})
    return len(rows),3*len(free),rank(rows)


class Ladders(unittest.TestCase):
    def test_two_widths_mixed_sites(self):
        modes=[(0,0),(1,1),(0,1),(1,0)]
        R=14
        for l in (3,5,7):
            g,d=ladder(modes,R,lambda p,j,k:l)
            actual=g.check()
            check_gap(g)
            ge,nums,op=ledger(R,2,4,2,Q(1,2))
            nums[l]=nums.get(l,0)+op
            self.assertEqual(d,Counter(nums))
            self.assertEqual(sum(d.values()),2*ge)
            self.assertEqual(actual['Ge'],ge)
            self.assertEqual(actual['Se'],sum(n*l for l,n in d.items()))

    def test_contact_exhaustion_at_side_pairs(self):
        for a,b in product([3,5,7],repeat=2):
            g,d=ladder([(0,0)],10,lambda p,j,k:a if j<=3 else b)
            g.check()
            check_gap(g)

    def test_step_pinned_rank(self):
        for wide in [0,1]:
            for n in [2,4,6]:
                rows,cols,r=leaf_rank(n,wide)
                self.assertEqual(cols,r)
                self.assertGreaterEqual(rows,cols)

    def test_calibration_and_absolute_budget(self):
        for R,h,off in product([10002,100002],[Q(1,7),Q(2)],[Q(0),Q(3,7),Q(1)]):
            e=Q(1)
            q=Q(347,1000)
            p=labels(R,h,e,off,Q(1,5),q)
            self.assertTrue(Q(1,5)<p<Q(3,10))
            for x in [Q(9,50),Q(19,100),Q(1,5),Q(31,150),Q(11,50)]:
                g,n,L=composition(R,h,e,off,x,p)
                self.assertTrue(3<L<7)
                self.assertEqual(sum(n.values()),2*g)
                self.assertTrue(min(n.values())>=0)
                self.assertEqual(sum(l*j for l,j in n.items()),g*(1/x-1))
                f_ch=x*sum(max(0,l-5)*j for l,j in n.items())/g
                self.assertLessEqual(f_ch,max(0,1-5*x)+100/R)
                if x==Q(1,5):
                    self.assertEqual(n[1]/(4*g),q)
                    self.assertEqual(5*g*f_ch, (780-28*p)*e-8*h-8*off)


if __name__=='__main__':
    unittest.main()
