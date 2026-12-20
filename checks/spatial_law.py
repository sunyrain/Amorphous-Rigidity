"""Verify the finite local and probability calculations in SPATIAL_LAW.md.

Standard library. Run from the project root with python3 -B checks/spatial_law.py.
The infinite-volume arguments in the text are separate from these checks.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
import unittest


def point(j):
    return (j, j*j, j**5)


def pluecker(i, j):
    a, b, c = point(i)
    x, y, z = point(j)
    return (x-a, y-b, z-c, b*z-c*y, c*x-a*z, a*y-b*x)


def axes(ids):
    return [pluecker(a, b) for a, b in zip(ids, ids[1:])]


def determinant(rows):
    """Bareiss elimination over the integers."""
    a = [list(row) for row in rows]
    n = len(rows)
    assert all(len(r) == n for r in a)
    sign = denom = 1
    for k in range(n-1):
        if not a[k][k]:
            j = next((i for i in range(k+1, n) if a[i][k]), None)
            if j is None:
                return 0
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                num = pivot*a[i][j]-a[i][k]*a[k][j]
                assert num % denom == 0
                a[i][j] = num//denom
        denom = pivot
    return sign*a[-1][-1]


def local_minors():
    six = axes(list(range(1, 8)))
    cycle = axes([1, 2, 3])+axes([1, 4, 5, 6, 3])
    stages = [
        ([1, 4, 5, 6, 7, 2], [1, 8, 9, 10, 2]),
        ([2, 11, 12, 13, 14, 3], [2, 15, 16, 17, 3]),
    ]
    cols = []
    for j, paths in enumerate(stages):
        for side, ids in enumerate(paths):
            for v in axes(ids):
                c = [0]*18
                c[6*j:6*j+6] = [(-1)**side*x for x in v]
                if not side:
                    c[12:] = v
                cols.append(c)
    return determinant(six), determinant(cycle), determinant(cols)


def auxiliary(variant):
    """One cell. A tuple (i,j,delta,role,lengths) denotes one three-stage connection.
    delta=0 stays within the cell. Deltas 1,2,3 target a neighbour in a positive axis.
    lengths is the triple of fixed-chain lengths. The other three lengths switch together.
    """
    assert variant in ("direct", "series")
    direct = (variant == "direct")
    for axis in range(1, 4):
        mids = ["M%d%d" % (axis, j) for j in range(1, 5)]
        vertices = ["C"]+mids+["C"]
        yield "C", "C", axis, direct, (1, 1, 1)
        for stage, width in enumerate((1, 17, 1, 17, 1)):
            preferred = (2 if width == 17 else 0) if direct else 1
            for j in range(width):
                yield (vertices[stage], vertices[stage+1], axis if stage == 4 else 0,
                       j < preferred, (1, 1, 1))
    ds = ["D1", "D2", "D3"]
    for u, v in combinations(ds, 2):
        for i in range(8):
            yield u, v, 0, i < 2, (5, 4, 4)
    for j, d in enumerate(ds):
        for i in range(2):
            yield "C", d, 0, True, (1 if j == 2 else 4, 4, 4)


def counts(variant, a):
    """G, Se and chain histogram by direct enumeration. Only a short triples matter."""
    links = list(auxiliary(variant))
    degree = Counter(i for u, v, *_ in links for i in (u, v))
    assert len(degree) == 16 and set(degree.values()) == {18}
    ge, hist = 2*len(links), Counter({3: 0})
    for d in degree.values():
        ge += 2*d+9
        hist[1] += 3*d-6+18
        hist[2] += 6
    for j, (_, _, _, _, fixed) in enumerate(links):
        hist.update(fixed)
        hist[3 if j < a else 5] += 3
    return ge, sum(k*n for k, n in hist.items()), hist


def chemistry(p, eta):
    r = eta*p/(1-p+eta*p) if eta else p*0
    a = 27*p+117*r
    x = 168/(856-a)
    return r, a, x


def route(variant, p, r):
    if variant == "direct":
        return p, r, 1-(1-p)**2*(1-r)**15
    if variant == "series":
        return r, p, 1-(1-p)*(1-r)**16
    raise ValueError(variant)


def occupancy(variant, p, r):
    d, u, v = route(variant, p, r)
    return d+(1-d)*u**3*v**2


def component_constant(variant, p, r):
    _, u, v = route(variant, p, r)
    return 3+3*(4-3*u-2*v+u**3*v**2)


def f_without_kappa(variant, p, r):
    a = 27*p+117*r
    a_d = 12*p+18*r
    return (6*component_constant(variant, p, r)+288-6*a_d)/(5136-6*a)


def invert(func, target, lo=Q(0), hi=Q(1), steps=48):
    assert func(lo) <= target <= func(hi)
    for _ in range(steps):
        mid = (lo+hi)/2
        if func(mid) < target:
            lo = mid
        else:
            hi = mid
    return lo, hi


def critical(variant, eta, threshold):
    l, h = invert(lambda p: occupancy(variant, p, chemistry(p, eta)[0]), threshold)
    return chemistry(l, eta)[2], chemistry(h, eta)[2]


def eta_at_maxwell(threshold):
    def r(p):
        return (16-27*p)/117
    l, h = invert(lambda p: occupancy("direct", p, r(p)), threshold, Q(1, 9), Q(16, 27))
    return tuple(r(p)*(1-p)/(p*(1-r(p))) for p in (h, l))


def report():
    print("integer minors", *local_minors())
    for eta in (Q(1), Q(1, 100), Q(0)):
        p = invert(lambda p: chemistry(p, eta)[1], Q(16))[0]
        r = chemistry(p, eta)[0]
        for variant in ("direct", "series"):
            q = occupancy(variant, p, r)
            c = component_constant(variant, p, r)
            f = f_without_kappa(variant, p, r)
            print(f"eta={eta}  {variant}  x=.20   p={float(p):.10f}  r={float(r):.10f}"
                  f"  Q={float(q):.10f}  c-kappa={float(c):.10f}"
                  f"  f=[{float(f):.10f},{float(f+Q(1,840)):.10f}] (rounded)")
            print("  Q -> x_c(%) and z_c, numerical evaluation of exact inverse")
            for threshold in (Q(1,5), Q(24881182,10**8), Q(1,2)):
                left, right = critical(variant, eta, threshold)
                assert right-left < Q(1,10**14)
                print(f"  {float(threshold):.8f}   {float(100*left):.9f}   {float(2+2*left):.9f}")
    print("cubic critical Q -> direct-pattern critical eta at x=.20")
    for threshold in (Q(1,5), Q(24881182,10**8), Q(1,2)):
        left, right = eta_at_maxwell(threshold)
        assert right-left < Q(1,10**12)
        print(f"  {float(threshold):.8f}   {float(left):.10f}")


def atomic_test_pair(fixed, T):
    """Two actual 18-port cores and one connection, all other ports unfilled.
    Returns the atomic graph. Dimer splitting keeps 3+4 internal arms per pair.
    """
    adjacency = []
    species = []

    def add(s):
        adjacency.append(set())
        species.append(s)
        return len(species)-1

    def chain(i, j, n):
        path = [i]+[add("Se") for _ in range(n)]+[j]
        for a, b in zip(path, path[1:]):
            assert b not in adjacency[a] and a != b
            adjacency[a].add(b)
            adjacency[b].add(a)

    def core():
        g = [add("Ge") for _ in range(45)]
        prism = [(i+u, (i+1) % 18+u) for u in (0, 18) for i in range(18)]
        prism += [(i, i+18) for i in range(18)]
        seen = Counter()

        def end(i):
            seen[i] += 1
            return g[36+i] if i < 9 and seen[i] == 3 else g[i]
        for k, (i, j) in enumerate(prism):
            chain(end(i), end(j), 2 if k < 6 else 1)
        for i in range(9):
            for _ in range(2):
                chain(g[i], g[36+i], 1)
        assert Counter(len(adjacency[i]) for i in g) == {3: 36, 4: 9}
        return g[10], g[12]

    left, right = core(), core()
    a, b = add("Ge"), add("Ge")
    for j, L in enumerate(fixed):
        for branch, ell in enumerate((L, T if isinstance(T, int) else T[j])):
            path = [left[branch], a, b, right[branch]]
            chain(path[j], path[j+1], ell)
    return adjacency, species


def square_rank(graph, prime=1000003):
    """Rank lower bound of the atomic square graph on an integer specialization."""
    xyz = [point(j+1) for j in range(len(graph))]
    edges = set()
    for v, nb in enumerate(graph):
        edges.update(combinations(sorted(nb | {v}), 2))
    pivots = {}
    for i, j in sorted(edges):
        a = [u-v for u, v in zip(xyz[i], xyz[j])]
        row = {3*i+d: (x % prime) for d, x in enumerate(a) if x % prime}
        row.update({3*j+d: (-x % prime) for d, x in enumerate(a) if x % prime})
        while row:
            k = max(row)
            value = row[k]
            if k not in pivots:
                inverse = pow(value, -1, prime)
                pivots[k] = {d: (inverse*x) % prime for d, x in row.items()}
                break
            for d, x in pivots[k].items():
                y = (row.get(d, 0)-value*x) % prime
                if y:
                    row[d] = y
                else:
                    row.pop(d, None)
    return len(pivots)


def pair_ranks():
    for fixed, T in product(((1, 1, 1), (1, 4, 4), (4, 4, 4), (5, 4, 4)), (3, 5)):
        graph, species = atomic_test_pair(fixed, T)
        assert species.count("Ge") == 92
        if fixed == (1, 1, 1):
            nullity = 6 if T == 3 else 12
        else:
            nullity = 12+fixed[0]+3*T-10
        yield fixed, T, len(graph), square_rank(graph), 3*len(graph)-nullity



# The first entry is the direct bundle. The other five are in series.
# Each pair is (number of connections, number with a favourable energy).
LAYOUTS = {
    "D":  ((1,1),(1,0),(17,2),(1,0),(17,2),(1,0)),
    "S":  ((1,0),(1,1),(17,1),(1,1),(17,1),(1,1)),
    "D2": ((2,2),(1,0),(16,1),(1,0),(17,2),(1,0)),
    "S2": ((2,0),(1,1),(16,1),(1,1),(17,1),(1,1)),
    "D9": ((1,1),(1,0),(17,1),(1,0),(17,1),(1,0)),
    "S9": ((1,0),(1,1),(17,1),(1,0),(17,1),(1,0)),
}


def stage_cell(name):
    """Return all 144 links. Reattach six side branches in the two-direct-link case."""
    direct, *detour = LAYOUTS[name]
    for axis in range(1,4):
        chain = ["C"]+["M%d%d" % (axis,j) for j in range(1,5)]+["C"]
        for j in range(direct[0]):
            yield "C", "C", axis, j < direct[1], (1,1,1)
        for step, (width, fav) in enumerate(detour):
            for j in range(width):
                yield (chain[step], chain[step+1], axis if step == 4 else 0,
                       j < fav, (1,1,1))
    for u, v, _, fav, fixed in auxiliary("direct"):
        if fixed[1] == 1 or u == "C":
            continue
        yield u, v, 0, fav and name[-1] != "9", fixed
    for axis in range(1,4):
        for j in range(1,3):
            u = "M%d%d" % (axis,j) if direct[0] == 2 else "C"
            yield u, "D%d" % axis, 0, name[-1] != "9", (1 if axis == 3 else 4, 4, 4)


def stage_chemistry(p, name, eta=Q(1,100)):
    h = 9 if name[-1] == "9" else 27
    r = eta*p/(1-p+eta*p)
    a = h*p+(144-h)*r
    return r, a, 168/(856-a)


def triple(q, delta=Q(1)):
    """With probability delta resample three independent stages.
    Integer numerators, common denominator equal to the sum."""
    n, m = q.numerator, q.denominator
    t, d = delta.numerator, delta.denominator
    b = m-n
    return ((d-t)*b*m*m+t*b**3, 3*t*n*b*b, 3*t*n*n*b, (d-t)*n*m*m+t*n**3)


def envelope(q, left, right, choose):
    """Monotone stochastic lower or upper law for a whole interval of delta."""
    a, b = triple(q,left), triple(q,right)
    tail = [choose(sum(a[j:])*sum(b), sum(b[j:])*sum(a)) for j in range(5)]
    return tuple(tail[j]-tail[j+1] for j in range(4))


def saturating_sum(a, b):
    c = [0]*4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[min(3,i+j)] += x*y
    return tuple(c)


def capacity_law(name, fav, rest):
    """Integer counts for edge capacities 0, 2, 4, 6. Independent disjoint bundles."""
    def bundle(n, h):
        out = (1,0,0,0)
        for k in range(n):
            out = saturating_sum(out, fav if k < h else rest)
        return out
    direct, *stages = LAYOUTS[name]
    losses = (1,0,0,0)
    for width, h in stages:
        losses = saturating_sum(losses,bundle(width,h)[::-1])
    return saturating_sum(bundle(*direct),losses[::-1])


def capacity_at(name, p, delta=Q(1), eta=Q(1,100)):
    r = stage_chemistry(p,name,eta)[0]
    return capacity_law(name,triple(p,delta),triple(r,delta))


def shear_bounds(name, steps=36):
    """Bracket first possible shear by Q+ = 1/5, guarantee it by Q- = 1/2."""
    def solve(upper):
        lo, hi = Q(0), Q(1)
        for _ in range(steps):
            p = (lo+hi)/2
            mass = capacity_at(name,p)
            if upper:
                below = 5*(sum(mass)-mass[0]) < sum(mass)
            else:
                below = 2*mass[3] < sum(mass)
            if below:
                lo = p
            else:
                hi = p
        return stage_chemistry(lo if upper else hi,name)[2]
    return solve(True), solve(False)


def stage_report():
    print("independent stages at eta=.01, x=.20")
    print("layout   P(capacity=0,2,4,6)   conservative shear bounds x (%)")
    for name in LAYOUTS:
        p = invert(lambda t: stage_chemistry(t,name)[1], Q(16))[0]
        a = capacity_at(name,p)
        low, high = shear_bounds(name)
        print(f"{name:>3}   " + " ".join(f"{float(Q(i,sum(a))):.9f}" for i in a) +
              f"    [{float(100*low):.9f}, {float(100*high):.9f}] (rounded)")


def partitions(n):
    if n == 1:
        yield (0,)
        return
    for base in partitions(n-1):
        for new in range(max(base)+2):
            yield base+(new,)


def endpoint_defects(n, edges):
    """Maximum deficiency with terminals 0 and n-1 together or separated."""
    best = [None,None]
    for tags in partitions(n):
        k = int(tags[0] != tags[-1])
        value = 6*max(tags) - sum(w for i,j,w in edges if tags[i] != tags[j])
        best[k] = max(value,best[k]) if best[k] is not None else value
    return tuple(best)


def terminal_capacity(n, edges):
    a, b = endpoint_defects(n,edges)
    return 6-max(0,b-a)


def shell_certificate():
    """A single molecular stage admitting an ordinary distance cutoff in both states."""
    pts = [(0,0,0),(0,5,0),(0,8,4),(3,12,4),(6,8,4),(6,5,0),
           (6,0,0),(3,5,4),(3,0,-4)]
    def axis(i,j):
        a,b,c = pts[i]
        x,y,z = pts[j]
        return x-a,y-b,z-c,b*z-c*y,c*x-a*z,a*y-b*x
    def path(ids):
        return list(zip(ids,ids[1:]))
    single = path([0,8,6])
    short = path([0,1,7,5,6])
    long = path([0,1,2,3,4,5,6])
    for cycle in (single+short,single+long):
        edges = {tuple(sorted(e)) for e in cycle}
        ids = sorted(set(u for pair in cycle for u in pair))
        for i,j in combinations(ids,2):
            r2 = sum((x-y)**2 for x,y in zip(pts[i],pts[j]))
            assert r2 == 25 if (i,j) in edges else r2 >= 36
    return determinant([axis(*e) for e in single+short]), determinant([axis(*e) for e in long])


class SpatialLaw(unittest.TestCase):
    def test_coordinate_minors(self):
        self.assertEqual(local_minors(), (-4727808000, -10160640000,
            -982100181701348187453231795876655508017448484864000000000))

    def test_full_atom_square_graph_ranks(self):
        for fixed, T, n, observed, predicted in pair_ranks():
            self.assertEqual(observed, predicted, (fixed, T, n))

    def test_placement_and_histograms(self):
        edges = [list(auxiliary(v)) for v in ("direct", "series")]
        self.assertEqual([e[:3]+e[-1:] for e in edges[0]], [e[:3]+e[-1:] for e in edges[1]])
        for row in edges:
            self.assertEqual(len(row), 144)
            self.assertEqual(sum(int(e[3]) for e in row), 27)
            self.assertEqual(sum(int(e[3]) for e in row if e[-1] == (1, 1, 1)), 15)
            for axis in (1, 2, 3):
                self.assertEqual(sum(e[2] == axis for e in row), 2)
        for a in range(145):
            for variant in ("direct", "series"):
                ge, se, hist = counts(variant, a)
                self.assertEqual((ge, se), (1008, 4128-6*a))
                self.assertEqual(sum(hist.values()), 2*ge)
                self.assertEqual(hist, {1: 1400, 2: 96, 3: 3*a, 4: 64, 5: 456-3*a})
                q = sum(max(k-2, 0)*n for k, n in hist.items())
                self.assertEqual(q, 1496-6*a)
                if a == 16:
                    self.assertEqual(Q(q,se), Q(25,72))
                    self.assertEqual(Q(288,se), Q(1,14))

    def test_routes_from_enumerated_edges(self):
        p, r = Q(4, 7), Q(1, 31)
        for variant in ("direct", "series"):
            # Group parallel edges on the first axis directly from the cell list.
            grouped = defaultdict(list)
            indices = ["C", "M11", "M12", "M13", "M14", "C"]
            labels = list(zip(indices, indices[1:]))+[("C","C")]
            for a, b, delta, role, _ in auxiliary(variant):
                if (a,b) in labels and delta in (0,1):
                    grouped[(a,b)].append(p if role else r)
            probs = []
            for pair in labels:
                fail = Q(1)
                for t in grouped[pair]:
                    fail *= 1-t
                probs.append(1-fail)
            connected = isolated = Q(0)
            for statuses in product((0,1), repeat=6):
                weight = Q(1)
                for bit, u in zip(statuses, probs):
                    weight *= u if bit else 1-u
                # Direct edge joins 0 and 5, with five edges along the detour.
                groups = [{i} for i in range(6)]
                for bit, (i,j) in zip(statuses, [(j,j+1) for j in range(5)]+[(0,5)]):
                    if bit and groups[i] is not groups[j]:
                        union = groups[i] | groups[j]
                        for k in union:
                            groups[k] = union
                connected += weight*(5 in groups[0])
                isolated += weight*len({frozenset(g) for g in groups if not (g & {0,5})})
            self.assertEqual(connected, occupancy(variant,p,r))
            self.assertEqual(3+3*isolated, component_constant(variant,p,r))

    def test_conditional_weights(self):
        # Reduced cell, two preferred and three disfavoured positions.
        eta = Q(1, 100)
        for k in range(6):
            def distribution(t):
                p, r = t/(1+t), eta*t/(1+eta*t)
                w = [comb(2,j)*comb(3,k-j)*p**j*(1-p)**(2-j)*r**(k-j)*(1-r)**(3-k+j)
                     for j in range(max(k-3,0), min(k,2)+1)]
                return [x/sum(w) for x in w]
            self.assertEqual(distribution(Q(3,8)), distribution(Q(17,11)))

    def test_composition_and_thresholds(self):
        for eta, variant, low, high in [
                (Q(1), "direct", 2028962, 2123322),
                (Q(1,100), "direct", 1975754, 1996811),
                (Q(1,100), "series", 2011214, 2028137),
                (Q(0), "direct", 1975076, 1994066),
                (Q(0), "series", 2008534, 2018030)]:
            a,_ = critical(variant, eta, Q(1,5))
            _,b = critical(variant, eta, Q(1,2))
            self.assertGreater(a, Q(low,10**7))
            self.assertLess(b, Q(high,10**7))
        lo, hi = eta_at_maxwell(Q(1,2))[0], eta_at_maxwell(Q(1,5))[1]
        self.assertGreater(lo, Q(5,229))
        self.assertLess(hi, Q(401,1000))

    def test_at_maxwell(self):
        # Enclose even nonmonotone component expressions using termwise bounds.
        pl, ph = invert(lambda p: chemistry(p,Q(1,100))[1], Q(16))
        rl, rh = [chemistry(p,Q(1,100))[0] for p in (pl,ph)]
        for variant, qmin, qmax, fmin, fmax in [
                ("direct",54192,54193,6099,6219), ("series",7225,7226,5698,5818)]:
            self.assertGreater(occupancy(variant,pl,rl), Q(qmin,10**5))
            self.assertLess(occupancy(variant,ph,rh), Q(qmax,10**5))
            _,ul,vl = route(variant,pl,rl)
            _,uh,vh = route(variant,ph,rh)
            cmin = 3+3*(4-3*uh-2*vh+ul**3*vl**2)
            cmax = 4+3*(4-3*ul-2*vl+uh**3*vh**2)
            self.assertGreater((6*cmin+288-6*(12*ph+18*rh))/5040, Q(fmin,10**5))
            self.assertLess((6*cmax+288-6*(12*pl+18*rl))/5040, Q(fmax,10**5))

    def test_algebraic_separation(self):
        # At x=.20, p = 11/20 is the split for the two elementary bounds on Q_series.
        r = lambda p: (16-27*p)/117
        for p in (Q(1,9), Q(11,20)):
            self.assertLess(r(p)+p**3, Q(1,5))
        high = Q(16,27)
        self.assertLess(r(Q(11,20))+high**3*(high+16*r(Q(11,20)))**2, Q(1,5))
        for j in range(1,10):
            for k in range(j):
                p, t = Q(j,10), Q(k,10)
                self.assertGreater(occupancy("direct",p,t), occupancy("series",p,t))
                self.assertEqual(p-t+(1-p)*t**3-(1-t)*p**3, (p-t)*(1-p)*(1-t)*(1+p+t))



    def test_mixed_stage_square_graphs(self):
        for fixed in ((1,1,1),(1,4,4),(4,4,4),(5,4,4)):
            for T in product((3,5), repeat=3):
                if len(set(T)) == 1:
                    continue
                graph, _ = atomic_test_pair(fixed,T)
                if fixed == (1,1,1):
                    nullity = 6+2*T.count(5)
                else:
                    nullity = 12+fixed[0]+sum(T)-10
                self.assertEqual(square_rank(graph),3*len(graph)-nullity,(fixed,T))

    def test_point_cutoff_certificate(self):
        self.assertEqual(shell_certificate(), (3456000,-1382400))

    def test_all_stage_layouts(self):
        for name in LAYOUTS:
            ls = list(stage_cell(name))
            degree = Counter(i for u,v,*_ in ls for i in (u,v))
            self.assertEqual(len(degree),16)
            self.assertEqual(set(degree.values()),{18})
            self.assertEqual(len(ls),144)
            self.assertEqual(sum(f for _,_,_,f,_ in ls),9 if name[-1]=="9" else 27)
            self.assertEqual(Counter(fixed for *_,fixed in ls), {
                (1,1,1):114, (1,4,4):2, (4,4,4):4, (5,4,4):24})
            partner = ("D" if name[0]=="S" else "S")+name[1:]
            self.assertEqual([e[:3]+e[4:] for e in ls],
                             [e[:3]+e[4:] for e in stage_cell(partner)])
        for name,typ in (("D","direct"),("S","series")):
            self.assertEqual(list(stage_cell(name)),list(auxiliary(typ)))

    def test_terminal_composition(self):
        # Six vertices, every possible assignment of 0, 2, 4, 6 to the six edges.
        all_parts = list(partitions(6))
        self.assertEqual(len(all_parts),203)
        links = [(0,5)]+[(j,j+1) for j in range(5)]
        compressed = [(int(t[0]!=t[5]), 6*max(t), [j for j,(a,b) in enumerate(links) if t[a]!=t[b]])
                      for t in all_parts]
        for weights in product(range(0,7,2), repeat=6):
            a, b = -100, -100
            for split, offset, crossing in compressed:
                score = offset-sum(weights[j] for j in crossing)
                if split:
                    b = max(score,b)
                else:
                    a = max(score,a)
            expect = min(6,weights[0]+max(0,sum(weights[1:])-24))
            self.assertEqual(6-max(0,b-a),expect)
        self.assertEqual(terminal_capacity(2,[(0,1,2)]*4),6)

    def test_bundles_reduce_to_old_case(self):
        p = Q(4,7)
        for name,typ in (("D","direct"),("S","series")):
            r = stage_chemistry(p,name)[0]
            law = capacity_at(name,p,Q(0))
            self.assertEqual(law[1:3],(0,0))
            self.assertEqual(Q(law[3],sum(law)),occupancy(typ,p,r))

    def test_independent_brackets(self):
        limits = {"D":(1967272,2023523),"S":(2008553,2045405),
                  "D2":(1964981,1991050),"S2":(2006850,2040731),
                  "D9":(1964336,1990863),"S9":(2003898,2190222)}
        for name,(low,high) in limits.items():
            x,y = shear_bounds(name)
            self.assertGreater(x,Q(low,10**7))
            self.assertLess(y,Q(high,10**7))
            p1,p2 = invert(lambda p: stage_chemistry(p,name)[1],Q(16))
            L = capacity_at(name,p1)
            U = capacity_at(name,p2)
            if name in ("D2","D9"):
                self.assertGreater(2*L[3],sum(L))
            if name in ("S","S2","S9"):
                self.assertLess(5*(sum(U)-U[0]),sum(U))

    def test_mixture_and_fixed_marginal_bounds(self):
        pl,ph = Q(5419,10000), Q(542,1000)
        rl,rh = Q(1169,100000),Q(117,10000)
        p0,p1 = invert(lambda p: stage_chemistry(p,"D")[1],Q(16))
        self.assertLess(pl,p0)
        self.assertGreater(ph,p1)
        self.assertLess(rl,stage_chemistry(p0,"D")[0])
        self.assertGreater(rh,stage_chemistry(p1,"D")[0])
        for j in range(4):
            start,end = Q(j,4),Q(j+1,4)
            low = [envelope(x,start,end,min) for x in (pl,rl)]
            high = [envelope(x,start,end,max) for x in (ph,rh)]
            D2 = capacity_law("D2",*low)
            S2 = capacity_law("S2",*high)
            S = capacity_law("S",*high)
            self.assertGreater(Q(D2[-1],sum(D2)),Q(634,1000))
            self.assertLess(1-Q(S2[0],sum(S2)),Q(154,1000))
            self.assertLess(1-Q(S[0],sum(S)),Q(134,1000))
        self.assertGreater(Q(9,10)*pl+pl**3/10,Q(503,1000))
        ps,rs = Q(121,144),Q(1,16)
        self.assertEqual(stage_chemistry(ps,"D9",Q(23,1815)),(rs,16,Q(1,5)))
        self.assertEqual(3*ps-2,Q(25,48))
        self.assertEqual(3*rs+3*rs**2,Q(51,256))
        self.assertLess(Q(51,256),Q(1,5))



    def test_simple_core_graph(self):
        deleted = {(0,j) for j in range(1,8)} | {(j,j+1) for j in range(8,20,2)}
        inside = set(combinations(range(20),2))-deleted
        self.assertEqual(len(inside),177)
        degree = Counter(i for pair in inside for i in pair)
        degree[0] += 6
        self.assertEqual(set(degree.values()),{18})
        lengths = [(5,4,4)]*30+[(1,4,4)]*10+[(1,1,1)]*140
        fixed = Counter(k for group in lengths for k in group)
        self.assertEqual(fixed, {1:430,4:80,5:30})
        self.assertEqual((20*45+2*180,20*78+sum(k*v for k,v in fixed.items())+540*5),
                         (1260,5160))
        self.assertEqual(20*66+fixed[1],1750)
        p0,r0 = Q(5,6), Q(5,84)
        self.assertEqual(12*p0+168*r0,20)
        self.assertEqual(r0*(1-p0)/(p0*(1-r0)),Q(1,79))
        eta = Q(1,100)
        r = lambda p: eta*p/(1-p+eta*p)
        lo,hi = invert(lambda p: 12*p+168*r(p),Q(20))
        self.assertGreater(lo**3,Q(63497,100000))
        self.assertLess(1-(1-r(hi))**3,Q(16319,100000))


if __name__ == "__main__":
    report()
    stage_report()
    unittest.main()
