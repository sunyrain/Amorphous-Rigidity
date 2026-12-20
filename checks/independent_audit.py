"""Independent audits of the counting, local mechanics and comparison steps.

Standard library only. Nothing imported from the project's other test modules.
Finite identities here say nothing by themselves about ergodicity or the box limit.
"""
from fractions import Fraction as Q
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
import random
import unittest
from functools import lru_cache


def slab_count(words, gap=(1009, 1046, 1084)):
    """Four switch tiles and ordinary layers, cyclic only in y.

    Connect adjacent y slices by the actual squared-length bands. Count only the
    components not containing a line of a single species through the whole slab.
    The y seam is artificial and is useful for testing the missing last segment.
    """
    steps = len(words[0][0])
    J = 4*(steps+1)
    ny, nx, nz = 2*J, 16, 14
    # Ordinary rows at 0,1,12,13. Two 5-layer tile rows in between.
    marks = {(x,y,z): (int(x%2==0 or (3*x+z)%5<2)
                           if z<2 or z>=12 else int(x%8==0))
             for x,y,z in product(range(nx),range(ny),range(nz))}
    peri = [(4,1),(5,1),(6,1),(6,2),(6,3),(5,3),(4,3),(4,2)]
    count0 = count1 = 0
    for cell,pair in enumerate(words):
        X,Z = 8*(cell%2), 2+5*(cell//2)
        for part,bits in enumerate(pair):
            # Trace each path separately, preserving its own identity.
            start = (part*J+steps+3)%ny
            marks[X+3,start,Z+1] = marks[X+3,(start+J-2)%ny,Z+1] = 1
            for j in range(1,J-2):
                marks[X+2,(start+j)%ny,Z+1] = 1
            for source in (0,4):
                pos = source
                u,v = peri[pos]
                marks[X+u,(start+1)%ny,Z+v]=1
                for j,bit in enumerate(bits):
                    for h in range(4):
                        pos = (pos+bit)%8
                        u,v = peri[pos]
                        marks[X+u,(start+2+4*j+h)%ny,Z+v]=1
            count0 += 5+8*sum(bits)
            count1 += 2-sum(bits)%2
    parent = {a:a for a in marks}
    def representative(a):
        while a!=parent[a]:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    ix,iy,iz = gap
    for (x,y,z),s in marks.items():
        for dx,dz in product((-1,0,1),repeat=2):
            other=x+dx,(y+1)%ny,z+dz
            if other not in marks:
                continue
            distance2 = (ix*dx)**2+iy**2+(iz*dz)**2
            t = marks[other]
            active = (1080000<=distance2<=1110000 and s==t)
            active |= ((2080000<=distance2<=2140000 or
                        2240000<=distance2<=2300000) and s==t==1)
            if active:
                parent[representative((x,y,z))]=representative(other)
    long = {representative((x,0,z))
            for x,z in product(range(nx),range(nz))
            if len({marks[x,y,z] for y in range(ny)})==1}
    roots = {representative(a) for a in marks}-long
    observed = Counter(marks[a] for a in roots)
    return (observed[0],observed[1]), (count0,count1)


def sub(a,b):
    return tuple(i-j for i,j in zip(a,b))


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def length_row(p,i,j):
    d = sub(p[i],p[j])
    return {3*a+k:sgn*d[k] for a,sgn in ((i,1),(j,-1)) for k in range(3)}


def torsion_row(p,a,b,c,d):
    """Rate of the angle from one projected arm to the next about t = c-b.

    Multiplication by |t| |t x (a-b)|^2 |t x (d-c)|^2 clears denominators.
    Obtain it by projecting the two arms onto the plane perpendicular to t.
    A change of basis in that plane cancels between the two angular rates.
    """
    t = sub(p[c],p[b])
    u = sub(p[a],p[b])
    v = sub(p[d],p[c])
    U,V = cross(t,u),cross(t,v)
    assert dot(U,U) and dot(V,V)
    row=Counter()
    for i,j,x,n,z in ((a,b,u,U,-dot(V,V)),(d,c,v,V,dot(U,U))):
        # z n . [ |t|^2 dot{x} - (x . t) dot{t} ]
        for k in range(3):
            row[3*i+k] += z*n[k]*dot(t,t)
            row[3*j+k] -= z*n[k]*dot(t,t)
            row[3*c+k] -= z*n[k]*dot(x,t)
            row[3*b+k] += z*n[k]*dot(x,t)
    return dict(row)


def modular_rank(rows,p=1000003):
    basis={}
    for raw in rows:
        w={k:t%p for k,t in raw.items() if t%p}
        while w:
            k=min(w)
            if k not in basis:
                s=pow(w[k],-1,p)
                basis[k]={j:s*t%p for j,t in w.items()}
                break
            f=w[k]
            for j,t in basis[k].items():
                v=(w.get(j,0)-f*t)%p
                if v:
                    w[j]=v
                else:
                    w.pop(j,None)
    return len(basis)


def closed_gear(types,seed):
    """Closed 4/2 network, all atom positions independent and integral.

    r rows of two Ge. In each row there are two distinct common Se. The
    corresponding Ge in successive rows are joined by chain pairs as in types.
    This is a rank check on the abstract bond graph, without a distance cutoff.
    """
    rng=random.Random(seed)
    r=len(types)
    g=2*r
    edges=[]
    n=g
    def path(i,j,l):
        nonlocal n
        for _ in range(l):
            edges.append((i,n))
            i,n=n,n+1
        edges.append((i,j))
    for j,pair in enumerate(types):
        for _ in range(2):
            path(2*j,2*j+1,1)
        for k,l in enumerate(pair):
            path(2*j+k,2*((j+1)%r)+k,l)
    p=[tuple(rng.randint(-23,23) for _ in range(3)) for _ in range(n)]
    adj=[set() for _ in p]
    for i,j in edges:
        adj[i].add(j)
        adj[j].add(i)
    assert list(map(len,adj))==[4]*g+[2]*(n-g)
    # The cosine rows are replaced by the opposite lengths with the two
    # arms retained. This preserves rank, not energy. Keep repeated rows.
    strong=[length_row(p,i,j) for i,j in edges]
    for nbr in adj:
        strong.extend(length_row(p,i,j) for i,j in combinations(nbr,2))
    weak=[torsion_row(p,a,b,c,d) for b,c in edges
          for a in adj[b]-{c} for d in adj[c]-{b}]
    return g,n,p,strong,weak


def solve(A,b):
    """Exact Gauss-Jordan elimination."""
    n=len(b)
    aug=[list(map(Q,row))+[Q(t)] for row,t in zip(A,b)]
    for k in range(n):
        i=next(i for i in range(k,n) if aug[i][k])
        aug[i],aug[k]=aug[k],aug[i]
        pivot=aug[k][k]
        aug[k]=[x/pivot for x in aug[k]]
        for j in range(n):
            if j!=k:
                t=aug[j][k]
                aug[j]=[x-t*y for x,y in zip(aug[j],aug[k])]
    return [r[-1] for r in aug]


def gram(rows):
    return [[dot(r,c) for c in zip(*rows)] for r in zip(*rows)]


def mv(A,v):
    return [dot(r,v) for r in A]


def minimum(A):
    n=len(A)
    z=[1]+[0]*(n-1)
    v=solve(A,z)
    return 1/v[0], [x/v[0] for x in v]


# Independent interval arithmetic for the mean-field model.
# Work with integer numerators of pmfs, and enumerate sorted triples.
TAIL_SCALE = 10**27
BIAS_TESTS = (
    (Q(1), '0.47729101929962', (897995,814317,668606,422130)),
    (Q(120409,23409), '0.24136787229712', (779070,708125,591566,479284)),
    (Q(30883,7803), '0.27677341888635', (797403,721367,602413,474823)),
    (Q(143,49), '0.31988894563638', (819762,738977,615767,467879)),
    (Q(559,245), '0.35574796019918', (838247,754769,627104,460540))
)


def edge_counts(p,bias):
    a,b=p.numerator,p.denominator
    m,n=bias.numerator,bias.denominator
    return (n*(b-a)**4,n*a*(b-a)**3,n*b*a*(b-a)**2,
            n*b*b*a*(b-a),m*b**3*a)


def y_counts(a):
    return tuple(i-j for i,j in zip((TAIL_SCALE,)+a,a+(0,)))


@lru_cache(None)
def step_stats(a,weight):
    """Cavity flow, direct vertex surpluses, strong and marginal support."""
    y=y_counts(a)
    assert min(y)>=0
    sums=[0]*13
    for i,j,k in combinations_with_replacement(range(5),3):
        mult=1 if i==k else 3 if i==j or j==k else 6
        sums[i+j+k]+=mult*y[i]*y[j]*y[k]
    M=[0]*5
    V=R=strong=weak=0
    for t,c in enumerate(sums):
        x=min(4,max(0,6-t))
        for j,d in enumerate(weight):
            M[max(0,j-x)]+=c*d
        for i,d in enumerate(y):
            V+=c*d*max(0,t+i-6)
            R+=2*c*d*max(0,i-x)
            strong+=c*d*(t+i>6)
            weak+=c*d*(t+i>=6)
    numer=[sum(M[i:]) for i in range(1,5)]
    den=sum(weight)*TAIL_SCALE**2
    assert sum(M)==den*TAIL_SCALE
    return (tuple(z//den for z in numer),tuple((z+den-1)//den for z in numer),
            V,R,strong,weak)


def upper_derivative(low,high,p,q,b):
    """Upper bound by direct independent bounds on every mass."""
    mass=[Q(i-j,TAIL_SCALE) for i,j in zip((TAIL_SCALE,)+high,low+(0,))]
    assert b>=1
    weights=(0,q*(1-p)**3,q*(1-p)**2,q*(1-p),q*b)
    weights=[f/(1-p+b*p) for f in weights]
    rows=[]
    for i in range(1,5):
        # Sum over the four possible derivative coordinates at once.
        rows.append(3*sum(weights[w]*mass[y]*mass[z]
            for w in range(i,5) for y,z in product(range(5),repeat=2)
            if 1<=6+i-w-y-z<=4))
    return max(rows)


def top_interval(p,q,b,centre):
    """Descending iteration from all ones proves maximality, not just existence."""
    S=TAIL_SCALE
    low=tuple((v-10)*S//10**6 for v in centre)
    high=tuple((v+10)*S//10**6 for v in centre)
    P,Qw=edge_counts(p,b),edge_counts(q,b)
    assert all(a<b for a,b in zip(low,step_stats(low,P)[0]))
    assert all(a<b for a,b in zip(step_stats(high,Qw)[1],high))
    a,u=low,(S,)*4
    for k in range(500):
        an=step_stats(a,P)[0]
        un=step_stats(u,Qw)[1]
        if (a,u)==(an,un):
            break
        a,u=an,un
    assert all(x<=y<=z<=t for x,y,z,t in zip(low,a,u,high))
    _,_,v1,r1,l1,m1=step_stats(a,P)
    _,_,v2,r2,l2,m2=step_stats(u,Qw)
    return tuple(Q(z,S**4) for z in (v1-r2,v2-r1,l1,l2,m1,m2)),k


def audit_possible_branches(p,q,b,centre):
    """Only zero or the displayed box can have nonnegative surplus.

    Start with 11 slices of the first tail above the gap at 1/12.
    Use an asymmetric split in any coordinate with insufficient contraction.
    """
    S=TAIL_SCALE
    P,Qw=edge_counts(p,b),edge_counts(q,b)
    low=tuple((z-10)*S//10**6 for z in centre)
    high=tuple((z+10)*S//10**6 for z in centre)
    stack=[((S*i//12,0,0,0),((i+1)*S//12,)*4) for i in range(1,12)]
    checked=0
    while stack:
        l,u=stack.pop()
        checked+=1
        assert checked<2000
        for t in range(15):
            r,_,_,f,*_=step_stats(l,P)
            _,s,g,*_=step_stats(u,Qw)
            if g<f or all(x<=i<=j<=y for x,i,j,y in zip(low,l,u,high)):
                break
            l=tuple(map(max,l,r))
            u=tuple(map(min,u,s))
            if any(i>j for i,j in zip(l,u)):
                break
        else:
            size,k=max((v-w,i) for i,(w,v) in enumerate(zip(l,u)))
            assert size>3
            z=l[k]+size*2//5
            left=tuple(min(x,z) if j>=k else x for j,x in enumerate(u))
            right=tuple(max(x,z) if j<=k else x for j,x in enumerate(l))
            stack.extend(((l,left),(right,u)))
    return checked,upper_derivative(low,high,p,q,b)


def full_supercritical(b,s,centre):
    """Enclose the largest branch on an entire supercritical interval."""
    S=TAIL_SCALE
    low=tuple((v-10)*S//10**6 for v in centre)
    base=Q(s)-Q(1,10**8)
    raw=edge_counts(base,b)
    assert Q(raw[0],sum(raw))+Q(1,10000)<Q(1,5)
    assert all(x<=y for x,y in zip(low,step_stats(low,raw)[0]))
    @lru_cache(None)
    def envelope(p):
        w=edge_counts(p,b)
        l,u=low,(S,)*4
        for _ in range(18):
            l=step_stats(l,w)[0]
            u=step_stats(u,w)[1]
        return l,u
    stack=[(base,Q(1))]
    count=0
    peak=0
    while stack:
        p,q=stack.pop()
        assert q-p>Q(1,10**7), (b,float(p),float(q))
        J=upper_derivative(envelope(p)[0],envelope(q)[1],p,q,b)
        if J>=Q(19,20):
            mid=(p+q)/2
            stack.extend(((p,mid),(mid,q)))
        else:
            count+=1
            peak=max(peak,J)
    return count,peak


class IndependentAudit(unittest.TestCase):
    def test_stitched_switch_tiles(self):
        rng=random.Random(20261219)
        for n in (4,7,12):
            for g in ((1001,1040,1078),(1014,1053,1090)):
                words=[[[rng.randrange(2) for _ in range(n)] for _ in range(2)]
                       for _ in range(4)]
                measured,expected=slab_count(words,g)
                self.assertEqual(measured,expected)

    def test_vandermonde_and_uncalibrated_support(self):
        # Reconstruct the signed measure without the residue formula.
        for m in (3,4,6,11,17):
            d=Q(1,16*m*m)
            X=[d]+[16*d*j*j for j in range(1,m+1)]
            w=solve([[x**j for x in X] for j in range(m+1)],[-1]+[0]*m)
            norm=1+sum(max(v,0) for v in w)
            self.assertEqual(norm,-sum(min(v,0) for v in w))
            self.assertGreaterEqual(1/norm,Q(15,19))
            mu=sum(max(v,0)*x for v,x in zip(w,X))/norm
            self.assertLessEqual(mu,Q(2,15*m))
            for j in range(1,m+1):
                self.assertEqual(dot([x**j for x in X],w),0)
            self.assertNotEqual(dot([x**(m+1) for x in X],w),0)
            for t in (1,1003):
                h=Q(1,32*t)
                for beta in (h,Q(0)):
                    gamma=Q(4,5)+Q(7,160*(m+2))
                    b=(Q(1,5)-2*beta*gamma)/(1-beta)
                    star=(b-Q(3,4)*mu)/(Q(1,4)-h)
                    self.assertTrue(d<star<1)
                    q_min=(1-beta)*h
                    q_max=(1-beta)*(h+Q(3,4)/norm)
                    self.assertGreater(Q(9,10)*q_max,Q(1,2))
                    self.assertGreaterEqual(Q(9,5)*q_min,Q(1,20*t))
                    D=120*t/d
                    ell=3/d
                    wcost=(ell+1)*(2*ell+1)/(3*ell)+Q(21,5)/d**2/ell
                    self.assertLess(wcost/D,h)
                    self.assertLessEqual(q_min+beta+wcost/D,Q(3,32*t))

    def test_closed_ge_se_strong_and_torsion(self):
        # D,F, redundant short pair, two disengaged types with/without extra modes.
        choices=((2,2),(1,3),(1,1),(5,5),(7,7))
        for seed,types in enumerate(combinations_with_replacement(choices,3)):
            g,n,_,s,d=closed_gear(types,1100+seed)
            r=modular_rank(s)
            count=max(1,types.count((5,5))+types.count((7,7)))
            internal=4*types.count((7,7))
            self.assertEqual(3*n-r,6*count+internal)
            cycles=int(all(a<5 for a,b in types))
            extra=2*types.count((1,1))+6*cycles
            self.assertEqual(len(s)-r-g,6+extra)
            self.assertEqual(modular_rank(s+d),3*n-6)
            self.assertEqual(len(s)-3*n-g,5*g-n)

    def test_coplanar_ring_requires_perturbation(self):
        # The six different lengths of a four-cycle and its two diagonals
        # have rank 5 for a flat ring and rank 6 for a skew ring.
        for h in (0,1):
            p=[(2,0,0),(-2,0,0),(0,3,0),(0,-3,h)]
            rows=[length_row(p,a,b) for a,b in combinations(range(4),2)]
            self.assertEqual(modular_rank(rows),5+h)

    def test_torsion_kernel_and_sign(self):
        for end in ((0,1,2),(0,2,0),(0,-1,0)):
            p=[(1,1,0),(1,0,0),(0,0,0),end]
            r=torsion_row(p,0,1,2,3)
            def value(v):
                return sum(v[i//3][i%3]*t for i,t in r.items())
            for w in ((1,1,1),(3,2,-7),(5,-1,2)):
                self.assertEqual(value([w]*4),0)
                self.assertEqual(value([cross(w,x) for x in p]),0)
            v=[(0,0,0)]*3+[cross((-1,0,0),end)]
            self.assertEqual(value(v),dot(end,end))

    def test_preconditioned_compliance_moments(self):
        # The inverse of a fixed reference is dense. Each state-dependent
        # row is rank one. The remaining rows keep the joint matrix positive.
        n=6
        def rows(bits):
            out=[[1,0,0,0],[1,1,1,0],[0,2,0,1],[0,0,1,-1]]
            for j,bit in enumerate(bits):
                if bit:
                    out.append([j-2,1,-1,1])
                else:
                    out.append([1,j%3,1,-1])
            return out
        ref=gram(rows([0]*n))
        z=solve(ref,[1,0,0,0])
        sums=[[0]*n for _ in range(2)]
        direct=[0,0]
        for bits in product((0,1),repeat=n):
            s=sum(bits)%2
            A=gram(rows(bits))
            direct[s]+=1/minimum(A)[0]
            v=z
            for j in range(n):
                sums[s][j]+=v[0]
                v=solve(ref,mv(A,v))
        self.assertEqual(sums[0],sums[1])
        self.assertNotEqual(*direct)

    def test_balanced_three_site_changes(self):
        # Old and new compare only on a subset of coordinates. Neither
        # restricted block by itself controls the full specimen.
        rng=random.Random(296)
        for _ in range(50):
            common=[[int(i==j) for j in range(6)] for i in range(6)]
            common+=[[rng.randrange(-3,4) for _ in range(6)] for _ in range(4)]
            active=[rng.sample(range(6),3) for _ in range(2)]
            R=[tuple(rng.randrange(-2,3) for _ in a) for a in active]
            scales=[Q(rng.randint(1,5),rng.randint(2,6)) for _ in range(2)]
            both=[]
            for typ in range(2):
                rows=list(common)
                for i,a in enumerate(active):
                    # The changed rows have a common support in the old and
                    # the new energy. Stiffnesses vary on both rows separately.
                    row=[0]*6
                    for k,j in enumerate(a):
                        row[j]=R[i][k]*(scales[i] if typ else 1)
                    rows.append(row)
                both.append(rows)
            old,new=(minimum(gram(rows)) for rows in both)
            local=sum(dot(r,old[1])**2 for r in both[0][-2:])
            L=max(max(x*x,1/(x*x)) for x in scales)
            self.assertLessEqual(abs(old[0]-new[0]),(L-1)*local)
            energy=[dot(r,old[1])**2 for r in both[0][-2:]]
            eta=local/old[0]
            b_over_a=new[0]/old[0]
            trial=1+sum((s*s-1)*e/old[0] for s,e in zip(scales,energy))
            inverse=1+sum((1/(s*s)-1)*e/old[0] for s,e in zip(scales,energy))
            self.assertLessEqual(b_over_a,trial)
            self.assertGreaterEqual(b_over_a,1/inverse)
            self.assertLessEqual(max(b_over_a,1/b_over_a),1+(L-1)*eta)

    def test_local_bound_achieved_on_both_sides(self):
        for eta,L in product((Q(1,100),Q(1,3),Q(4,5)),(Q(1),Q(4,3),Q(100))):
            # Both have old energy 1 and old edited fraction eta.
            # Parallel: one internal coordinate, uncoupled, so old motion is optimal.
            A=[[1,0],[0,1]]
            B=[[1-eta+L*eta,0],[0,1]]
            a,u=minimum(A)
            b,v=minimum(B)
            self.assertEqual(a,1)
            self.assertEqual(u,v)
            self.assertEqual(b/a,1+(L-1)*eta)
            # Series: the motion of the interface between the springs relaxes.
            c=1/(1-eta)
            A=[[c,-c],[-c,c+1/eta]]
            B=[[c,-c],[-c,c+1/(eta*L)]]
            a,u=minimum(A)
            b,v=minimum(B)
            self.assertEqual(a,1)
            self.assertEqual(u[1]**2/eta,eta)
            self.assertEqual(a/b,1+(L-1)*eta)

    def test_two_loading_matrix_bound(self):
        rng=random.Random(60)
        def add(A,B):
            return [[x+y for x,y in zip(r,s)] for r,s in zip(A,B)]
        def transpose(A):
            return list(zip(*A))
        def mul(A,B):
            return [[dot(r,c) for c in zip(*B)] for r in A]
        def invert(A):
            return transpose([solve(A,[int(j==i) for j in range(len(A))])
                              for i in range(len(A))])
        def minimize(A):
            # Two load coordinates, two internal displacements.
            core=[r[2:] for r in A[2:]]
            U=[[1,0],[0,1]]+mul(invert(core),[[-x for x in r[:2]] for r in A[2:]])
            return U,mul(transpose(U),mul(A,U))
        def dominates(A,B):
            P=add(A,[[-x for x in r] for r in B])
            self.assertEqual(P[0][1],P[1][0])
            self.assertTrue(P[0][0]>=0 and P[1][1]>=0)
            self.assertGreaterEqual(P[0][0]*P[1][1],P[0][1]**2)
        for _ in range(25):
            def spd():
                return gram([[int(i==j) for i in range(4)] for j in range(4)]
                            +[[rng.randrange(-5,6) for i in range(4)] for j in range(3)])
            C,A,B=spd(),spd(),spd()
            U,K=minimize(add(C,A))
            _,M=minimize(add(C,B))
            cost=add(C,mul(A,mul(invert(B),A)))
            H=mul(transpose(U),mul(cost,U))
            R=mul(transpose(U),mul(add(B,C),U))
            dominates(M,mul(K,mul(invert(H),K)))
            dominates(R,M)

    def test_discrete_korn_identity_on_tetrahedra(self):
        from itertools import permutations
        rng=random.Random(61)
        n=4
        # 6 tetrahedra per cube, each of volume 1/6. The affine map is symmetric.
        E=[[3,-2,1],[-2,-1,5],[1,5,-4]]
        v={}
        for p in product(range(n+1),repeat=3):
            b=mv(E,p)
            if all(0<i<n for i in p):
                b=[x+rng.randint(-10,10) for x in b]
            v[p]=b
        full,twosym,sqdiv=0,0,0
        for start in product(range(n),repeat=3):
            for perm in permutations(range(3)):
                p=start
                columns=[None]*3
                for axis in perm:
                    y=tuple(a+(i==axis) for i,a in enumerate(p))
                    columns[axis]=sub(v[y],v[p])
                    p=y
                full+=sum(dot(col,col) for col in columns)
                twosym+=Q(sum((columns[i][j]+columns[j][i])**2
                              for i,j in product(range(3),repeat=2)),2)
                sqdiv+=sum(columns[i][i]-E[i][i] for i in range(3))**2
        self.assertEqual(twosym-full-sqdiv,6*n**3*sum(dot(r,r) for r in E))
        self.assertLessEqual(full,twosym)

    def test_two_fields_need_only_two_points(self):
        # z=0 is the tested cell. Its ball contains a fixed occupied cell 5.
        # Distinct displacement components can be treated independently.
        U=[3,-2,1,7,-5,4]
        R=[-8,7,3,2,11,-3]
        old,new={},{}
        for bits in product((0,1),repeat=5):
            ids=[i for i,b in enumerate(bits+(1,)) if b]
            old[bits]=(1-bits[0])*sum(U[0]-U[i] for i in ids)**2
            new[bits]=sum(U[0]-U[i]-R[i] for i in ids)**2+(1-bits[0])*R[0]**2
        def degree(Y):
            # Boolean Moebius inversion.
            H=dict(Y)
            for k in range(5):
                for bits in H:
                    if bits[k]:
                        H[bits]-=H[bits[:k]+(0,)+bits[k+1:]]
            return max(sum(x) for x,a in H.items() if a)
        self.assertEqual(degree(old),3)
        self.assertEqual(degree(new),2)

    def test_two_fields_zero_cost_extension(self):
        rng=random.Random(610)
        for n in (7,15,24):
            for _ in range(10):
                # At least one atom in every ball of radius two.
                N=[int(i%3==0 or rng.randint(0,1)) for i in range(n)]
                T=[rng.randint(-50,50) if b else None for b in N]
                B=[[i for i in range(n) if abs(i-z)<=2 and N[i]] for z in range(n)]
                U=[Q(sum(T[i] for i in b),len(b)) for b in B]
                R=[t-w if t is not None else 0 for t,w in zip(T,U)]
                for z,b in enumerate(B):
                    self.assertEqual(sum(U[z]-U[i]-R[i] for i in b)**2+(1-N[z])*R[z]**2,0)
                    if N[z]:
                        self.assertEqual(U[z]+R[z],T[z])

    def test_chain_condensation_reads_six_atoms(self):
        # Cartesian derivatives computed directly at integer positions.
        # Row weights make the length derivative d . dd and the angular
        # derivative (|u||v|)^3 d cos(theta), without changing kernels.
        def angular(p,i):
            u,v=sub(p[i-1],p[i]),sub(p[i+1],p[i])
            U,V,C=dot(u,u),dot(v,v),dot(u,v)
            row={}
            for j in range(3):
                a=U*V*v[j]-C*V*u[j]
                b=U*V*u[j]-C*U*v[j]
                row[3*(i-1)+j]=a
                row[3*i+j]=-a-b
                row[3*(i+1)+j]=b
            return row
        def arrays(p):
            n=len(p)-2
            rows=[length_row(p,j,j+1) for j in range(1,n)]
            rows.extend(angular(p,i) for i in range(1,n+1))
            interior=[{i:v for i,v in row.items() if 6<=i<3*n}
                      for row in rows]
            return rows,interior
        rng=random.Random(8367)
        for n in list(range(2,10))+[21,83]:
            p=[tuple(rng.randrange(-11,12) for _ in range(3))
               for _ in range(n+2)]
            rows,interior=arrays(p)
            # The modular lower bounds meet the row / column upper bounds.
            self.assertEqual(modular_rank(rows),2*n-1)
            self.assertEqual(modular_rank(interior),min(2*n-1,3*(n-2)))
            if n>=5:
                # Full row rank of internal block certifies exact silence.
                continue
            self.assertLessEqual(len(p),6)
            A=[[r.get(i,0) for i in range(6,3*n)] for r in rows]
            J=[*range(6),*range(3*n,3*n+6)]
            B=[[r.get(i,0) for i in J] for r in rows]
            def residual(b):
                v=mv(B,b)
                coef=solve(gram(A),[dot(a,v) for a in zip(*A)])
                rem=sub(v,mv(A,coef))
                self.assertTrue(all(dot(a,rem)==0 for a in zip(*A)))
                self.assertLessEqual(dot(rem,rem),dot(v,v))
                return rem
            # Try six rigid velocities as well as a nonrigid loading.
            bnd=[p[i] for i in (0,1,n,n+1)]
            for e in ((1,0,0),(0,1,0),(0,0,1)):
                self.assertFalse(any(residual(list(e)*4)))
                self.assertFalse(any(residual([x for t in bnd for x in cross(e,t)])))
            self.assertTrue(any(residual(list(range(12)))))
        # A planar five-Se chain fails the full-rank hypothesis.
        rows,interior=arrays([(i,i*i,0) for i in range(7)])
        self.assertEqual(modular_rank(rows),9)
        self.assertTrue(all(i%3!=2 for r in interior for i,v in r.items() if v))
        self.assertLessEqual(modular_rank(interior),6)

    def test_retained_star_and_ge_only_anchors(self):
        # The retained indicator is a polynomial of degree three in atoms.
        for present,b,c in product((0,1), repeat=3):
            self.assertEqual(present*(b+c-b*c),int(present and (b or c)))
        # A shared Se must not be counted twice. Interior Se and empty
        # cells are both absent from the reduced velocity field.
        state=['Ge','shared','Ge','first','inside','empty','first','Ge']
        DG={'shared':2,'first':1,'inside':0,'empty':0,'Ge':0}
        flags=[]
        for t in state:
            d=DG[t]
            flags.append(int(t=='Ge')+d-d*(d-1)//2)
        self.assertEqual(flags,[1,1,1,1,0,0,1,1])
        vel=[1,-3,5,17,None,None,2,-4]
        anchors=[[j for j,t in enumerate(state) if abs(i-j)<=3 and t=='Ge']
                 for i in range(len(state))]
        u=[Q(sum(vel[j] for j in S),len(S)) for S in anchors]
        r=[t-w if t is not None else 0 for t,w in zip(vel,u)]
        for i,S in enumerate(anchors):
            self.assertTrue(S)
            self.assertEqual(sum(u[i]-u[j]-r[j] for j in S)**2
                             +(1-flags[i])*r[i]**2,0)
            if flags[i]:
                self.assertEqual(u[i]+r[i],vel[i])

    def test_ensemble_maximal_root_and_giant(self):
        targets=('97.51587','91.53528','92.57111','93.79775','94.76713')
        strict=('94.99788','86.56506','87.95174','89.60155','90.93205')
        cells=[41,47,53,45,41]
        for (b,s,centre),weak,high,n in zip(BIAS_TESTS,targets,strict,cells):
            p=Q(s)
            q=p+Q(1,10**14)
            r=p-Q(1,10**8)
            t=q+Q(1,10**8)
            count,J=audit_possible_branches(r,t,b,centre)
            self.assertEqual(count,n)
            self.assertLess(J,Q(9,10))
            top_interval(r,t,b,centre)
            left,_=top_interval(p,p,b,centre)
            right,_=top_interval(q,q,b,centre)
            self.assertLess(left[1],0)   # strict, not just nonpositive
            self.assertGreater(right[0],0)
            vals,_=top_interval(p,q,b,centre)
            for i,v in ((2,high),(4,weak)):
                self.assertTrue(all(abs(100*z-Q(v))<Q(1,200000)
                                    for z in vals[i:i+2]))
                self.assertLess(vals[i+1]-vals[i],Q(1,10**13))
            if b==1:
                self.assertTrue(all(abs(100*z/(z+2)-Q('19.26665'))<Q(1,200000)
                                    for z in (p,q)))

    def test_ensemble_supercritical_continuation(self):
        expected=[6,18,15,11,9]
        for (b,s,c),cells in zip(BIAS_TESTS,expected):
            count,J=full_supercritical(b,s,c)
            self.assertEqual(cells,count)
            self.assertLess(J,Q(19,20))
        # Evaluate the giant at x=0.2. Cases D and B are subcritical.
        cases=[(0,Q(1,2),'98.62328'),(1,Q('.306'),'98.36103'),
               (2,Q('.306'),'96.54221'),(3,Q('.35'),'97.12545')]
        for i,p,rounded in cases:
            b,s,c=BIAS_TESTS[i]
            self.assertGreater(p,Q(s)+Q(1,10**14))
            S=TAIL_SCALE
            low=tuple((z-10)*S//10**6 for z in c)
            high=(S,)*4
            w=edge_counts(p,b)
            for _ in range(220):
                low=step_stats(low,w)[0]
                high=step_stats(high,w)[1]
            lo,hi=[Q(step_stats(v,w)[-1],S**4) for v in (low,high)]
            self.assertLessEqual(lo,hi)
            self.assertLess(hi-lo,Q(1,10**20))
            for val in (lo,hi):
                self.assertLess(abs(100*val-Q(rounded)),Q(1,200000))
        self.assertLess(Q(21,46),Q(BIAS_TESTS[0][1]))
        self.assertLess(Q('.35'),Q(BIAS_TESTS[4][1]))

    def test_ensemble_supercritical_two_blocks(self):
        # Raising the exact rational exponentials to 400 eliminates
        # every denominator in the entropy exponents. No logarithms.
        def power(x,k):
            self.assertEqual(k.denominator,1)
            return x**int(k)
        y=Q(7,100)
        d=1-5*y/4
        prod=(power(y,200*y)*power(1-y,1200*(1-y))*power(d,-800*d)
              *power(Q(3,4),-600*y)*power(Q(1,4),-400*y))
        self.assertLess(prod,1)
        a,c=Q(1,10),Q(3,200)
        q=(1+c)**2+2*a*(c+Q(1,5))+6*a*a
        for y,r in product((Q(7,100),Q(17,200)),(Q(0),Q(3,200))):
            value=q**800*power(a,-1600*y)*power(c,-1600*r)*power(Q(6),-600*y)
            for x in (y,1-y-r,r):
                if x:
                    value*=power(x,1200*x)
            self.assertLess(value,Q(1,100000))

    def test_ensemble_integer_edge_increment(self):
        # Keep *all* partitions.  Adding an integer unit of edge weight
        # tests membership in the maximal optimizer, including equalities.
        def labels(prefix,n):
            if len(prefix)==n:
                yield prefix
            else:
                for k in range(max(prefix)+2):
                    yield from labels(prefix+(k,),n)
        n=6
        partitions=list(labels((0,),n))
        self.assertEqual(len(partitions),203)
        pairs=[(i,j) for i,j in combinations(range(n),2) if j-i!=3]
        self.assertEqual(len(pairs),12)
        rng=random.Random(1926665)
        for _ in range(25):
            w=[rng.randint(0,4) for e in pairs]
            def costs(v):
                return [sum(a for (i,j),a in zip(pairs,v) if h[i]==h[j])
                        -6*(n-1-max(h)) for h in partitions]
            vals=costs(w)
            opt=max(vals)
            coarse=min((h for h,c in zip(partitions,vals) if c==opt),key=max)
            for k,(i,j) in enumerate(pairs):
                if w[k]==4:
                    continue
                v=w[:]
                v[k]+=1
                self.assertEqual(max(costs(v))-opt,int(coarse[i]==coarse[j]))

    def test_ensemble_tree_inclusion_and_edge_accounting(self):
        # Depth one with all exterior vertices present. Check the tree
        # maximum under the inclusive convention by exhaustive enumeration.
        rng=random.Random(97516)
        for _ in range(150):
            outer=[sum(rng.randint(0,4) for j in range(3)) for i in range(4)]
            weight=[rng.randint(0,4) for i in range(4)]
            y=[max(0,w-max(0,6-s)) for w,s in zip(weight,outer)]
            ans=[]
            for root in (0,1):
                ans.append(max(-6*root+sum(v*(s+root*w-6)
                    for v,w,s in zip(k,weight,outer))
                    for k in product((0,1),repeat=4)))
            self.assertEqual(ans[1]-ans[0],sum(y)-6)
        for a,b,w in product(range(-7,8),range(-7,8),range(5)):
            x,z=(min(4,max(0,d)) for d in (a,b))
            y,t=max(0,w-z),max(0,w-x)
            strict_i,strict_j=(y>a),(t>b)
            both=(y>=a) and (t>=b)
            if w<4:
                self.assertEqual(both,x+z<=w)
            if strict_i and y>0:
                self.assertLessEqual(x+z,w-1)
            if y==a and t==b:
                self.assertEqual(y+t,w)
            self.assertEqual(y*strict_i+t*strict_j,
                w*strict_i*strict_j+max(0,w-x-z))

    def test_ensemble_capacity_probe_factorization(self):
        # A-side and B-side residuals are independent at each test;
        # enumerate all local rows and both order conventions at ties.
        for W,L,R in product(range(5),repeat=3):
            y,z=max(0,W-R),max(0,W-L)
            self.assertEqual(max(0,y+z-W),max(0,W-L-R))
            self.assertEqual(max(0,W-y-z),max(0,min(L,W)+min(R,W)-W))
            for a in range(W+1):
                for b in range(W-a+1):
                    if L+R>=W and a<=L and b<=R and a+b==W:
                        self.assertEqual(max(0,a-y)+max(0,b-z),max(0,W-y-z))
                    elif L+R<W and a>=L and b>=R:
                        self.assertEqual(max(0,a-y)+max(0,b-z),0)

    def test_local_force_transfer_without_uniform_comparison(self):
        # Old edited energy (x + y)^2 + z^2 and new edited energy 2(x + y)^2.
        # The old kernel is strictly smaller, but the old optimal force is
        # still in the range of the new block because z=0 at equilibrium.
        A=[[1,1,0],[1,2,0],[0,0,2]]
        B=[[2,2,0],[2,3,0],[0,0,1]]
        a,u=minimum(A)
        b,v=minimum(B)
        fx=u[0]+u[1]
        self.assertEqual(u[2],0)
        old_unchanged=u[1]**2
        force_cost=old_unchanged+fx**2/2
        self.assertEqual(a*a/force_cost,b)
        self.assertLess(b,old_unchanged+2*fx**2)
        self.assertEqual(a,Q(1,2))
        self.assertEqual(b,Q(2,3))


if __name__=="__main__":
    unittest.main()
