"""Audit the 380-atom coordinates against local environments and neutron data.

Pure Python 3.9+. Exact integer distance tests, graph counts and finite
observable comparisons. Optional --direct checks all 216 coordinate ranks.
The Grace file for --bath is a public data file, read as text only.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from math import acos, degrees, factorial, fsum, isqrt, sqrt
from pathlib import Path
from statistics import mean

if __package__:
    from . import periodic_geometry as geo, bath_diagnostics as bath, extract_bath
else:
    import periodic_geometry as geo, bath_diagnostics as bath, extract_bath

c=geo.c
U=geo.U
SELECT=("000000","000100","111000","222000","000010","000011")
MORE=("100000","200000")
COLUMNS=tuple((i,j) for i in range(1,5) for j in range(i,5))
LOCAL=((2,2),(2,3),(3,3))
SHA=("31c3ec0ef8d3386dd60f68aa3cbddd29848278ff4e39a6b542b12f82a28b7a5b",
     "42fec396103f61608ca5ed67a2f5e138971e53ba6a1dabda99c43f51cd7dc7cd")


def fingerprints():
    return tuple(sha256(p.read_bytes()).hexdigest() for p in
                 (c.DATA/"case380.json",geo.COORDS))


def canonical(u,v):
    """Distinct partner keys in the periodic cover. u,v are lifted atoms."""
    (i,g),(j,h)=sorted([u,v])
    assert i!=j
    return i,j,c.add(h,c.neg(g))


def hist(a):
    return tuple(sorted(Counter(a).items()))


def lift(root,adj):
    i,g=root
    return {(j,c.add(g,h)) for j,h in adj[i]}


def two_ball(i,ge,adj):
    """Canonical element-labelled induced ball, covalent graph radius two.

    In the cases using this helper no edges join same-level vertices. List
    every permutation of level one; a terminal vertex is then determined by
    its element and the subset of level one it touches. Keep multiplicities.
    """
    root=(i,c.ZERO)
    a=lift(root,adj)
    b=set().union(*(lift(v,adj) for v in a))-{root}
    assert a.isdisjoint(b)
    nb={u:lift(u,adj) for u in b}
    assert all(t.isdisjoint(b) for t in nb.values())
    def key(seq):
        leaves=sorted((k in ge,tuple(j for j,t in enumerate(seq) if t in vs))
                      for (k,_),vs in nb.items())
        return tuple(k in ge for k,_ in seq),tuple(leaves)
    return i in ge,min(map(key,permutations(a)))


class Topology:
    """All observables are reconstructed from bonds, with no rank input."""
    def __init__(self,ge,bonds):
        self.ge=ge
        self.adj=c.adjacency(ge,bonds)
        self.g=len(ge)
        self.se=c.N-self.g
        self.lengths=c.trace(ge,self.adj)
        self.bridge=Counter()
        self.se_types=Counter()
        self.paths=Counter({i:0 for i in ge})
        self.partners=Counter({i:0 for i in ge})
        self.next_ge=Counter()
        for i,nn in enumerate(self.adj):
            if i in ge:
                continue
            kind=sum(j in ge for j,_ in nn)
            self.se_types[kind]+=1
            if kind==2:
                self.bridge[canonical(*nn)]+=1
            if kind==0:
                self.next_ge[sum(k in ge for j,_ in nn for k,_ in self.adj[j] if k!=i)]+=1
        for (u,v,g),m in self.bridge.items():
            self.paths[u]+=m
            self.paths[v]+=m
            self.partners[u]+=1
            self.partners[v]+=1
        self.CS=sum(m==1 for m in self.bridge.values())
        self.ES=sum(m for m in self.bridge.values() if m==2)
        assert self.ES==24 and self.ES+self.CS==self.se_types[2]
        assert self.se_types[0]==self.se-4*self.g+self.CS+self.ES
        assert sum(self.next_ge.values())==self.se_types[0]
        assert self.next_ge[2]==self.lengths[3]
        assert self.next_ge[1]==2*sum(v for k,v in self.lengths.items() if k>=4)
        self.degree=tuple(Counter(self.partners.values())[i] for i in range(5))
        self.J=Counter()
        for (i,j,g),m in self.bridge.items():
            self.J[tuple(sorted((self.paths[i],self.paths[j])))]+=m
        assert sum(self.J.values())==self.se_types[2]
        assert 2*sum(self.bridge.values())==sum(self.paths.values())
        assert 2*len(self.bridge)==sum(self.partners.values())

    def radius2(self):
        return hist(two_ball(i,self.ge,self.adj) for i in range(c.N))

    def stars(self):
        """Joint count of four arm lengths and multiplicity of ES participation."""
        def lengths(i):
            for j,g in self.adj[i]:
                u,v=i,j
                length=0
                while v not in self.ge:
                    u,v=v,next(w for w,_ in self.adj[v] if w!=u)
                    length+=1
                yield length
        return hist((tuple(sorted(lengths(i))),self.paths[i]-self.partners[i])
                    for i in self.ge)

    def signature(self,ids=LOCAL):
        return tuple(self.J[i] for i in ids)

    def walks(self,distinct_partner=False):
        """Count runs of three single-Se bridges, up to path reversal."""
        return sum(m*(self.paths[i]-(m if distinct_partner else 1))*
                     (self.paths[j]-(m if distinct_partner else 1))
                   for (i,j,g),m in self.bridge.items())

    def se_fractions(self):
        return tuple(Q(v,self.se) for v in (self.se_types[0],self.CS,self.ES))


@lru_cache(None)
def graph(code):
    return Topology(*c.atom_graph(*geo.getrules(code)))


@lru_cache(None)
def rank_from_certificates(code):
    """Use the matching combinatorial bounds verified by periodic_geometry.py.

    Re-establish their equality for all cells using the --direct option.
    """
    *_,a,b=c.certificate(*geo.getrules(code))
    return b-a


def check_rank(code):
    ranked,_=geo.check(code)
    assert ranked[6]==rank_from_certificates(code)
    return ranked[6]


def table(keys=LOCAL,known_g=False):
    out=defaultdict(set)
    for code in geo.codes():
        z=graph(code)
        key=(z.g if known_g else None,z.signature(keys))
        out[key].add(rank_from_certificates(code))
    return out


def sufficient(d,zero_only=False):
    return all(len(set(t==0 for t in r))==1 if zero_only else len(r)==1 for r in d.values())


@lru_cache(None)
def signatures():
    return frozenset(graph(code).signature() for code in geo.codes())


def classify(key):
    """Finite lookup certificate. No extrapolation beyond the supplied family."""
    if key not in signatures():
        raise ValueError("no rank assignment outside the 100 observed tuples")
    exceptions={0:{(6,10,6),(6,10,7)},
                2:{(6,10,5),(7,10,5),(7,11,6),(7,11,7)},
                4:{(7,10,4),(7,11,5),(8,11,5)},
                5:{(4,10,8),(4,10,9),(7,7,9),(7,7,10)}}
    for rank,collection in exceptions.items():
        if key in collection:
            return rank
    return 6


def grouped(keys=(),h4=False,walks=None):
    """Known Ge count and CS count, optional h4 and walk statistic."""
    out=defaultdict(set)
    for code in geo.codes():
        z=graph(code)
        key=(z.g,z.CS,z.degree[4] if h4 else None,z.signature(keys),
             z.walks(walks) if walks is not None else None)
        out[key].add(rank_from_certificates(code))
    return out


def scan(direct=False):
    assert fingerprints()==SHA
    codes=list(geo.codes())
    tally=Counter()
    for code in codes:
        z=graph(code)
        rank=check_rank(code) if direct else rank_from_certificates(code)
        assert rank==classify(z.signature())
        tally[rank]+=1
    assert tally=={0:8,2:12,4:6,5:16,6:174}
    assert len(table())==100 and sufficient(table())
    pair=((2,2),(3,3))
    assert sufficient(table(pair,True),True)
    assert not sufficient(grouped(),True)
    for option,total in [(False,176),(True,164)]:
        d=grouped(walks=option)
        assert len(d)==total and sufficient(d)
    assert sufficient(grouped(((1,3),(3,3))))
    assert not any(sufficient(grouped((v,)),True) for v in COLUMNS)
    assert [v for v in COLUMNS if sufficient(grouped((v,),True),True)]==[(3,4)]
    assert not any(sufficient(grouped((v,),True)) for v in COLUMNS)
    stats=[]
    for known in (False,True):
        for n in range(1,4):
            opts=[table(t,known) for t in combinations(COLUMNS,n)]
            stats.append((known,n,len(opts),sum(sufficient(v,True) for v in opts),
                          sum(sufficient(v) for v in opts)))
    assert all(row[-2:]==want for row,want in zip(stats,
                         [(0,0),(0,0),(12,5),(0,0),(4,0),(36,13)]))
    return tally,stats


class Geometry:
    """Reconstruct the chemistry independently from the Cartesian cell."""
    def __init__(self,code,source=geo.COORDS):
        side,pos=geo.coordinates(code,source)
        self.side,self.pos=side,pos
        assert side>2*11*U
        bonds=[]
        pairs=[]
        degree=Counter()
        for i,j in combinations(range(c.N),2):
            r,g=geo.nearest(pos[i],pos[j],side)
            if r<geo.CUTOFF**2:
                bonds.append((i,j,g))
                degree[i]+=1
                degree[j]+=1
                assert r<(2_401_000 if source==geo.COORDS else 2_430_000)**2
            else:
                assert r>2_914_000**2
            if 4*r<side**2:
                pairs.append((i,j,g,r))
        ge={i for i in degree if degree[i]==4}
        expected,b=c.atom_graph(*geo.getrules(code))
        assert ge==expected
        assert set(bonds)=={canonical((i,c.ZERO),(j,h)) for i,j,h in b}
        self.t=Topology(ge,bonds)
        self.by_pair=defaultdict(list)
        self.SS_close=[]
        self.pair_angles=defaultdict(list)
        for i,j,g,r in pairs:
            tag=("SeSe","GeSe","GeGe")[int(i in ge)+int(j in ge)]
            self.by_pair[tag].append(r)
            if tag=="SeSe" and 2_890_000**2<=r<=3_150_000**2:
                self.SS_close.append((i,j,g,r))
        for yy in self.by_pair.values():
            yy.sort()
        for i,nn in enumerate(self.t.adj):
            for (j,g),(k,h) in combinations(nn,2):
                u=geo.distance_vector(side,pos,i,j,g)
                v=geo.distance_vector(side,pos,i,k,h)
                z=degrees(acos(geo.dot(u,v)/sqrt(geo.dot(u,u)*geo.dot(v,v))))
                if i in ge:
                    key="SeGeSe"
                elif j in ge and k in ge:
                    key=("?","CS","ES")[self.t.bridge[canonical((j,g),(k,h))]]
                else:
                    key="GeSeSe" if j in ge or k in ge else "SeSeSe"
                self.pair_angles[key].append(z)

    def bridge_shell(self,milli,upper):
        """CS, ES, other unordered pairs in the given Ge-Ge interval."""
        a=Counter()
        for (i,j,h),n in self.t.bridge.items():
            d=geo.distance_vector(self.side,self.pos,i,j,h)
            if (milli*1000)**2<=geo.dot(d,d)<=(upper*1000)**2:
                a[n]+=1
        return a[1],a[2],self.count("GeGe",milli,upper)-a[1]-a[2]

    def near_common_neighbour(self):
        return sum(bool(lift((i,c.ZERO),self.t.adj)&lift((j,g),self.t.adj))
                   for i,j,g,_ in self.SS_close)

    def count(self,tag,milli,upper):
        lo,hi=(1000*milli)**2,(1000*upper)**2
        return sum(lo<=z<=hi for z in self.by_pair[tag])

    def norm(self,tag):
        return Q(2 if tag!="GeSe" else 1,self.t.se if tag=="SeSe" else self.t.g)

    def shell(self,tag,milli,upper):
        return self.count(tag,milli,upper)*self.norm(tag)

    def mz(self,tag):
        return float(self.norm(tag))*fsum(bath.kernel(sqrt(r)/U) for r in self.by_pair[tag])

    def lengths(self,tag):
        return [sqrt(r)/U for r in self.by_pair[tag] if r<geo.CUTOFF**2]

    def lower_weights(self,delta):
        """Rational lower bound on the nonnegative kernel after shifts.

        delta in angstrom for each pair, NOT the motion of one atom.
        """
        assert 0<=delta<=Q(".2")
        for i,j,_,r in self.SS_close:
            floor=isqrt(r)
            dist=Q(max(abs(floor-3_040_000),abs(floor+1-3_040_000)),U)
            x=Q(47,8)*(dist+delta)
            assert 0<=x<Q("2.1")
            sinc=1-x*x/6+x**4/120-x**6/5040
            assert 0<sinc<=1
            yield i,j,self.norm("SeSe")*sinc**4

    def short_lower(self,delta):
        return sum(w for i,j,w in self.lower_weights(delta))

    def must_move(self,radius,upper):
        """Minimum # Se moving farther than radius, from weighted degrees.

        The exact integer lower bound need not be attained. Giving each
        moving atom credit for *all* its incident pairs favours the cell.
        """
        costs=Counter()
        residual=Q(0)
        for i,j,w in self.lower_weights(2*radius):
            residual+=w
            costs[i]+=w
            costs[j]+=w
        n=0
        for x in sorted(costs.values(),reverse=True):
            if residual<=upper:
                break
            residual-=x
            n+=1
        assert residual<=upper
        return n


def fixed_contacts():
    """SS contacts surviving arbitrary motion at all editable sites."""
    u=Geometry("000000")
    moved=set()
    converted=set()
    for code in geo.codes():
        side,pos=geo.coordinates(code)
        assert side==u.side
        moved.update(i for i,v in enumerate(pos) if v!=u.pos[i])
        converted.update(graph(code).ge-u.t.ge)
    assert converted<=moved and len(converted)==5 and len(moved)==31
    u.SS_close=[rec for rec in u.SS_close if not moved.intersection(rec[:2])]
    assert len(u.SS_close)==201
    return u


TAGS=("GeGe","GeSe","SeSe")
# GeSe4, Bath-00664, Fig6_GeSe4_partials_k-space_v3.agr.
# Regenerate with --bath. Columns: value, RSS, arbitrary correlations,
# coefficient for missing low k. Reference for the offline test only.
RECIPROCAL={
 "GeGe": (.061851989549657,.032178423504585,.499745354732113,.004332788781637),
 "GeSe": (.194807518012929,.025931239774676,.402661193239517,.017331155126548),
 "SeSe": (.175381203647685,.004601827642030,.071454595378955,.017331155126548),
}


def certify_ss(path):
    """One-sided rational checks on the published decimal Se-Se data."""
    def arc(x,n):
        return sum(Q((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(n))
    p=Q("3.141592653589793")
    dp=Q("1e-15")
    assert p<16*arc(5,16)-4*arc(239,17)
    assert p+dp>16*arc(5,17)-4*arc(239,16)
    # The caller verifies the archive SHA. Retain its decimal precision.
    section=Path(path).read_text(encoding="latin1").split("@target G0.S2\n")[1]
    obs=[tuple(map(Q,row.split())) for row in section.split("&")[0].splitlines()
         if row and not row.startswith("@")]
    assert len(obs)==464 and Q("3.142")**31/factorial(31)<dp
    A=Q(47,8)
    r0=Q("3.04")
    x=Q(".8")
    base=4*(p+dp)**2*x*Q(".03359")/A*(2*r0*r0/3+1/(2*A*A))
    val,err,low=base,Q(0),Q(0)
    for n in range(1,471):
        k=Q(n,20)
        j=round(k*r0/(2*p))
        y=k*r0-2*j*p
        assert abs(y)<=p and j<=12
        # Both polynomials through degree 30. Taylor remainder and
        # reduction error are bounded by (1+2*12) times dp.
        sine=sum((-1)**m*y**(2*m+1)/factorial(2*m+1) for m in range(15))
        cosine=sum((-1)**m*y**(2*m)/factorial(2*m) for m in range(16))
        t=k/(2*A)
        if t<1:
            b,d=Q(2,3)-t*t+t**3/2,-2*t+3*t*t/2
        else:
            b,d=(2-t)**3/6,-(2-t)**2/2
        factor=-x*k/(10*A)
        w=factor*(-r0*b*sine+d*cosine/(2*A))
        e=abs(factor)*(r0*abs(b)+abs(d)/(2*A))*25*dp
        if n<7:
            low+=abs(w)+e
        else:
            K,v,s=obs[n-7]
            assert K==k and s>=0
            z=v+Q("2.5")-1
            val+=w*z+e*abs(z)
            err+=(abs(w)+e)*s
    assert val<Q(".17539") and err<Q(".07146") and low<Q(".01734")
    return val,err,low


def neutron(path):
    raw=extract_bath.read_grace(Path(path),extract_bath.REVISED["7"][1])
    certify_ss(path)
    out={}
    for i,tag,offset,factor in zip(range(3),TAGS,(3,0,-2.5),(1,4,4)):
        obs=[(k,v-offset,err) for k,v,err in raw[i]]
        assert len(obs)==464 and obs[0][0]==.35 and obs[-1][0]==23.5
        out[tag]=tuple(factor*v for v in bath.reciprocal(obs,4))
        assert max(abs(x-y) for x,y in zip(out[tag],RECIPROCAL[tag]))<1e-12
    return out


def radial():
    out={}
    d=bath.read_data()
    for tag,factor in zip(TAGS,(1,4,4)):
        obs=d["g4_"+tag]
        shells=[(2.,2.7),(2.89,3.15),(2.74,3.30),(3.40,3.80)]
        out[tag]=tuple(factor*bath.pairs(obs,4,a,b) for a,b in shells)
        out[tag]+=(factor*bath.radial_window(obs,4),)
    return out


def upper(H,J1,J0=10**6):
    """Conditional upward-rounded Se-Se bound. See GESE_CELL_TEST.md."""
    A=Q(47,8)
    r0=Q("3.04")
    assert min(H,J1,J0)>=0
    L=Q("125.66")
    assert 40*L/(A**4*(L-2*r0)**4)<Q("2.1e-8")
    assert 4*(1+1/(A*r0)**4)+Q("2.1e-8")<Q("4.001")
    assert 8/(A**4*(4-r0)**4)<Q("4")
    rho=Q(".03359")
    p=Q("3.142")
    x=Q(".8005")
    assert 4*p*p*Q(".8")*rho/A*(2*r0*r0/3+1/(2*A*A))<Q("1.116")
    obs=x/Q(".8")*(Q(".17539")+Q("1.116")*Q(".00003")/rho+
                      Q(".07146")+Q(".01734")*H)
    return obs+4*p*Q(".03362")*x*(Q("2.1e-8")*J0+Q("4.001")*J1)


def contrast(x,y):
    """Cell-to-cell differences, after the fixed input labelling."""
    t,u=x.t,y.t
    assert t.ge==u.ge and t.se_types==u.se_types and t.lengths==u.lengths
    assert t.next_ge==u.next_ge and t.se_fractions()==u.se_fractions()
    moved=Counter(i in t.ge for i in range(c.N) if x.pos[i]!=y.pos[i])
    p=Counter(dict(t.radius2()))
    q=Counter(dict(u.radius2()))
    changed=Counter()
    for k,n in (p-q).items():
        changed[k[0]]+=n
    def edges(t):
        return {canonical((i,c.ZERO),v) for i,a in enumerate(t.adj) for v in a}
    def bond_counts(e):
        a=Counter((i in t.ge)+(j in t.ge) for i,j,g in e)
        assert a[2]==0
        return a[1],a[0]
    a,b=edges(t),edges(u)
    assert bond_counts(a-b)==bond_counts(b-a)
    return ((moved[True],moved[False]),bond_counts(a-b),
            (changed[True],changed[False]),t.stars()==u.stars(),
            tuple(x.by_pair[k]==y.by_pair[k] for k in TAGS))


def report(direct=False,path=None):
    print("SHA-256",*fingerprints())
    tally,stats=scan(direct)
    print("ranks",tally)
    print("known_g size total separate_zero recover_rank")
    for row in stats:
        print(*row)
    print("windows 2:2.7 2.89:3.15 2.74:3.30 3.40:3.80 kernel")
    for tag,series in radial().items():
        print(tag,*series)
    print("k-space",neutron(path) if path else "offline reference")
    if not path:
        print(RECIPROCAL)
    hi=upper(10,Q(".1")),upper(1,Q(".01"))
    print("conditional upper bounds",*map(float,hi))
    u=fixed_contacts()
    print("fixed pairs",len(u.SS_close),"lower (0, .08 A)",
          *(float(u.short_lower(Q(i,100))) for i in (0,8)))
    print("extra Se moves (.00, .02, .04 A)",*(u.must_move(Q(i,100),hi[0])
                                                for i in (0,2,4)))
    cells={code:Geometry(code) for code in SELECT+MORE}
    for code,v in cells.items():
        z=v.t
        print(code,"Ge",z.g,"SSS CS ES",z.se_types[0],z.CS,z.ES,
              "degree",z.degree,"J",z.signature(),"W",z.walks(),z.walks(True),"rank",rank_from_certificates(code))
        print("chains",dict(z.lengths),"next Ge",dict(z.next_ge))
        print("pairs <=4 A",*(v.count(p,0,4000) for p in TAGS))
        print("kernel",*(v.mz(p) for p in TAGS))
        print("near SeSe (total, narrow, share)",len(v.SS_close),
              v.count("SeSe",2914,2916),v.near_common_neighbour())
        if code not in SELECT[:2]:
            continue
        print("GeGe CS ES other",v.bridge_shell(0,3400),v.bridge_shell(3400,3800))
        print("side, density",v.side/U,c.N/(v.side/U)**3)
        print("mean angles",[(p,mean(a)) for p,a in v.pair_angles.items()])
        print("mean bonds",mean(v.lengths("GeSe")),mean(v.lengths("SeSe")))
        print("short lower",*(float(v.short_lower(Q(u,100))) for u in (0,10,16)))
        for val in hi:
            print("must move (0, .02, .04, .05, .08 A)",
                  *(v.must_move(Q(i,100),val) for i in (0,2,4,5,8)))
    for a,b in (SELECT[:2],SELECT[2:4],MORE):
        print("contrast",a,b,*contrast(cells[a],cells[b]))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct",action="store_true",help="recheck all 216 ranks on coordinates")
    parser.add_argument("--bath",type=Path,help="original Fig6_GeSe4_partials_k-space_v3.agr")
    args=parser.parse_args()
    report(args.direct,args.bath)
