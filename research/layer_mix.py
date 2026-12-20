"""Finite support certificates for random layers. Pure Python 3.9+.

The hard tests use all atomic velocities of actual lifted patches.
The soft tests prescribe rigid velocities on small merged sets of stars.
All pivots and first variations are evaluated over a prime field solely
to certify nonzero rational minors at the given positions.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product

if __package__:
    from . import layer_rows as lr
else:
    import layer_rows as lr

pg, c = lr.pg, lr.c
ZERO, P = c.ZERO, c.PRIME
BASE, LONG, SHORT = "000000", "222000", "000011"
W = (117, 252, 366, 126, 146)
PORTS, CHAINS = c.labels()
CORE = lr.core_centers(BASE)
BODIES = frozenset([0] + [PORTS[i] for i in range(76) if i not in CORE])


def single(w, digit):
    j = (0, 1, 2, 4, 5)[W.index(w)]
    return "0"*j + str(digit) + "0"*(5-j)


@lru_cache(None)
def atom_data(code):
    ge, bonds = c.atom_graph(*pg.getrules(code))
    adj = c.adjacency(ge, bonds)
    return pg.coordinates(code), ge, bonds, adj


def bonds_by_pair(code):
    bonds = atom_data(code)[2]
    result = {(i, j): g for i, j, g in (lr.orient((i, ZERO), (j, g))[0]
                                         for i, j, g in bonds)}
    assert len(result) == len(bonds)
    return result


def ownership():
    """Return (event atom id, layer of slot minus layer of event)."""
    owns = {}
    for w, (a, b, i, j, g) in zip(W, c.SPEC["paired"] + c.SPEC["short"]):
        assert CHAINS[a][i] == w
        for chain, dx in ((a, 0), (b, g[0])):
            for z in CHAINS[chain]:
                assert z not in owns
                owns[z] = (w, dx)
    return owns


OWNS = ownership()
DIGITS = {w: (0, 1, 2) if w in W[:3] else (0, 1) for w in W}
DIGITS[None] = (0,)


def verify_geometry():
    """Check every compatible pair of slot states, including the seams."""
    side, p0 = pg.coordinates(BASE)
    positions = {i: [x] for i, x in enumerate(p0)}
    base = bonds_by_pair(BASE)
    bonds = {}
    for w in W:
        for m in DIGITS[w]:
            code = single(w, m)
            pos = atom_data(code)[0][1]
            for i, x in enumerate(pos):
                if x != p0[i]:
                    assert OWNS[i][0] == w
                if m and i in OWNS and OWNS[i][0] == w:
                    positions[i].append(x)
            mode = bonds[w, m] = bonds_by_pair(code)
            for (i, j), g in set(mode.items()) ^ set(base.items()):
                assert OWNS[i][0] == OWNS[j][0] == w
                assert g[0] == OWNS[j][1] - OWNS[i][1]
    assert side > 20*pg.U
    xs = [q[0] for a in positions.values() for q in a]
    assert max(xs)-min(xs) < 29*pg.U
    count = 0
    lo, hi, non = side**2, 0, side**2
    for i, j in combinations_with_replacement(range(c.N), 2):
        wi, di = OWNS.get(i, (None, 0))
        wj, dj = OWNS.get(j, (None, 0))
        same = wi is not None and wi == wj
        for a, b in product(DIGITS[wi], DIGITS[wj]):
            dd, g = pg.nearest(positions[i][a], positions[j][b], side)
            count += 1
            if i == j and g == ZERO:
                continue
            if same and a != b and g[0] == dj-di:
                # The closest image would require incompatible choices.
                # Every other image in this comparison is >= side/2 away.
                continue
            edge = (bonds[wi, a] if same and a == b else base).get((i, j))
            if same and a != b:
                assert edge is None or edge[0] == dj-di
                edge = None
            if edge is not None:
                assert g == edge
                lo, hi = min(lo, dd), max(hi, dd)
            else:
                non = min(non, dd)
    assert 2_300_000**2 <= lo <= hi <= 2_430_000**2 and non > 2_890_000**2
    # Every actual star has a homogeneous representative. At fixed centre
    # each involved event type is read at only one layer. Check the entire
    # union of possible neighbours, not just one state at a time.
    for i in range(c.N):
        nodes = {(i, ZERO)}
        for w in W:
            for a in DIGITS[w]:
                nodes.update(atom_data(single(w, a))[3][i])
        events = {(OWNS[j][0], g[0] - OWNS[j][1]) for j, g in nodes if j in OWNS}
        assert len(events) == len({w for w, n in events})
    return count, lo, hi, non


def body(i):
    """Owner and lift of Ge i inside one balanced cluster."""
    return (0, CORE[i]) if i in CORE else (PORTS.get(i, i), ZERO)


@lru_cache(None)
def links(code):
    """All nontrivial chains with 1 to 4 Se, oriented by the Ge numbers."""
    _, ge, _, adj = atom_data(code)
    out = []
    for x in lr.chains(ge, adj):
        if len(x) > 6:
            continue
        (i, _), (j, h) = x[0], x[-1]
        u, a = body(i)
        v, b = body(j)
        g = c.add(h, c.add(a, c.neg(b)))
        if u == v and g == ZERO:
            assert len(x) == 3
            continue
        assert abs(g[0]) <= 1
        out.append((u, v, g, a, b, tuple(x)))
    return tuple(out)


def verify_bodies():
    """Check the symbolic incidence assumptions behind the smaller systems."""
    assert len(BODIES) == 35
    base = set(links(BASE))
    assert len(base) == 69 and sum(7-len(x[-1]) for x in base) == 207
    # Each external edge-sharing pair has two common Se. The complete graph
    # on those four points is noncoplanar. Also check every long-chain block.
    seen = set()
    for code in (BASE, "111000", LONG, "000010", "000001", SHORT):
        coords, ge, _, adj = atom_data(code)
        for i in range(64, 76):
            if i in CORE:
                continue
            j = PORTS[i]
            common = sorted(set(adj[i]) & set(adj[j]))
            assert len(common) == 2
            pts = [(i, ZERO), (j, ZERO)] + common
            assert len(lr.lift_rank(coords, list(combinations(pts, 2)))) == 6
            seen.add((j, i))
        for x in lr.chains(ge, adj):
            ell = len(x) - 2
            if ell < 5:
                continue
            inside = x[2:ell]
            fixed = {(x[j], 0) for j in range(3, ell-2)}
            edges = list(zip(x[1:ell], x[2:ell+1])) + list(zip(x, x[2:]))
            cols = lr.columns(inside, fixed)
            mat = (lr.matrix_row(coords, a, b, cols) for a, b in edges)
            assert len(list(lr.independent(mat))) == len(cols) == len(edges)
        for i in range(76):
            assert set(adj[i]) == set(atom_data(BASE)[3][i])
            if code in ("111000", LONG):
                for j, g in adj[i]:
                    assert coords[1][j] == atom_data(BASE)[0][1][j]
        # The only variable atom in the original balanced patch is Se 225.
        for i, h in CORE.items():
            for j, g in adj[i]:
                if coords[1][j] != atom_data(BASE)[0][1][j]:
                    assert j == 225 and h[0] + g[0] == 0
    assert len(seen) == 3
    for w in W[:3]:
        for m in (1, 2):
            extra = set(links(single(w, m))) - base
            assert len(extra) == 2 and base <= set(links(single(w, m)))
            assert all(v == w and len(x) == 3 for u, v, g, a, b, x in extra)
            if m == 1:
                assert all(u == 0 and g == lr.core_centers("111000")[w]
                           for u, v, g, a, b, x in extra)
    for w in W[3:]:
        changed = set(links(single(w, 1)))
        def endpoints(rows):
            return {u for r in rows for u in r[:2]} - {w}
        assert endpoints(base-changed) == endpoints(changed-base)
        assert {(0, u) for u in endpoints(base-changed)} <= soft_set(3, -1)
        for u, v, g, a, b, x in changed ^ base:
            assert g[0] == a[0] == b[0] == 0 and all(p[0] == 0 for i, p in x)
    return sorted(seen)


def layers(sets):
    return {(n, i) for n, ids in sets.items() for i in ids}


def soft_set(n=1, start=0):
    one = layers({-1: BODIES - {0, 5, 24, 25, 33, 47},
                   0: BODIES - {9, 57, 58}, 1: {7}})
    return {(j+k, i) for j, i in one for k in range(start, start+n)}


def hard_set(label):
    if label == "s1":
        return "000001", layers({-1: {57}, 0: {0, 5, 24, 25, 33, 146}})
    if label == "s2":
        return SHORT, layers({-1: {57, 58}, 0: (BODIES - {7, 50, 57}) | {126, 146},
                              1: {0, 24, 33, 47}})
    assert label in ("l2", "l3", "l5a", "l5b", "l6")
    n = 2 if label == "l2" else 3
    s = {-1: {57, 58}, n-1: {0, 7, 24, 33, 47, 117}}
    for k in range(n-1):
        s[k] = set(BODIES) | set(W[:3])
    s[0].remove(7)
    s[n-2].remove(57)
    if label == "l6":
        s[2].remove(117)
    if label in ("l5a", "l5b"):
        s[2].remove(7)
        s[1].remove(252)
        if label == "l5a":
            s[0].remove(117)
        else:
            s[0].remove(252)
            s[1].remove(7)
    return LONG, layers(s)


def soft_exclusions():
    """The slots that must be kept free of an obstructing edit for one slip."""
    free = soft_set()
    blocked = set()
    for w in W:
        extra = set(links(single(w, 2 if w in W[:3] else 1))) - set(links(BASE))
        for u, v, g, a, b, x in extra:
            assert v == w
            for n, i in free:
                if i == u:
                    blocked.add((n+g[0], v))
        assert len({l[2][0] for l in extra}) == 1
    return sorted(blocked)


def hard_raw(label, neighbour=1):
    """A lifted atomic patch, with every selected star and every short
    chain between selected stars. neighbour changes Se 225 in the outer
    copy of S in the s2 patch. No periodic x identification is made.
    """
    code, U = hard_set(label)
    (side, p), ge, _, adj = atom_data(code)
    selected = set()
    for a in ge:
        u, h = body(a)
        selected.update((n+h[0], a) for n, i in U if i == u)
    edges = []
    required = set()

    def node(i, n, g=ZERO):
        return n+g[0], i, g[1], g[2]

    for n, i in sorted(selected):
        star = [node(i, n)] + [node(j, n, g) for j, g in adj[i]]
        required.update((star[0], x) for x in star[1:])
        edges.extend(combinations(star, 2))
    for x in lr.chains(ge, adj):
        if len(x) > 6:
            continue
        j, g = x[-1]
        for n, i in sorted(selected):
            if x[0][0] != i or (n+g[0], j) not in selected:
                continue
            seq = [node(k, n, h) for k, h in x]
            required.update(zip(seq, seq[1:]))
            edges.extend(zip(seq, seq[2:]))
            edges.extend(zip(seq[1:-1], seq[2:-1]))
    nodes = {a[:2] for e in edges for a in e}
    active = {(n, i) for n, i in U if i in W}
    relevant = W[:3] if code == LONG else W[3:]
    # Any used bond which is unavailable in some state must be protected
    # by the named events. This also covers the legs of every angle.
    for a, b in required:
        g = tuple(b[k]-a[k] for k in (0, 2, 3))
        i, j = a[1], b[1]
        assert (j, g) in adj[i]
        if i not in OWNS or j not in OWNS or OWNS[i][0] != OWNS[j][0]:
            continue  # verify_geometry checked that such bonds never change.
        w, dx = OWNS[i]
        if w in relevant and (a[0]-dx, w) not in active:
            assert all((j, g) in atom_data(single(w, m))[3][i] for m in DIGITS[w])
    xtra = set()
    for n, i in nodes:
        if i not in OWNS:
            continue
        w, dx = OWNS[i]
        if w in relevant and (n-dx, w) not in active:
            if any(atom_data(single(w, m))[0][1][i] != p[i] for m in DIGITS[w]):
                xtra.add((n, i))
    assert xtra == ({(1, 225)} if label == "s2" else set()), xtra

    def pos(a):
        if a[:2] in xtra:
            return atom_data(single(146, neighbour))[0][1][a[1]]
        return p[a[1]]

    order = c.order(lr.rows(code))
    cols = {x: 3*j for j, x in enumerate(sorted(nodes, key=lambda a: (order[a[1]], a[0])))}
    raw = []
    for a, b in edges:
        assert a[:2] != b[:2]
        g = tuple(b[k]-a[k] for k in (0, 2, 3))
        d = tuple(y-x+side*h for x, y, h in zip(pos(a), pos(b), g))
        raw.append((a[:2], b[:2], cols[a[:2]], cols[b[:2]], g, d))
    return len(selected), 3*len(nodes), raw


def atom_row(t, i, j, g, d):
    """Cartesian columns, then the common load L*(yy,zz,yz)."""
    r = {q+k: sign*x for q, sign in ((i, -1), (j, 1)) for k, x in enumerate(d)}
    r[t] = d[1]*g[1]
    r[t+1] = d[2]*g[2]
    r[t+2] = d[1]*g[2] + d[2]*g[1]
    return r


def echelon(rows, n, p=P):
    """Eliminate only the first n columns. Save all residual right-hand sides."""
    piv, residual = {}, []
    for row in rows:
        r = {k: x % p for k, x in row.items() if x % p}
        while r and min(r) < n:
            j = min(r)
            if j not in piv:
                z = pow(r[j], -1, p)
                piv[j] = {k: v*z % p for k, v in r.items()}
                break
            w = r[j]
            for k, x in piv[j].items():
                u = (r.get(k, 0)-w*x) % p
                if u:
                    r[k] = u
                else:
                    r.pop(k, None)
        else:
            if r:
                residual.append(r)
    return piv, residual


def backsolve(piv, n, rhs=None, free=None, p=P):
    z = [0]*n
    if free is not None:
        z[free] = 1
    for j in sorted(piv, reverse=True):
        z[j] = (-piv[j].get(rhs, 0)-sum(z[k]*v for k, v in piv[j].items() if k < n)) % p
    return z


def rank(rows):
    return len(list(lr.independent(rows)))


def hard_test(label, neighbour=1):
    """A nonzero load minor, and the span of its first derivatives.

    For a pivot row subset I in A, solve A_I X = -G_I. The derivative
    right hand sides are dA X + dG. Elimination by the same A gives the
    derivatives of the Schur rows, since A_I dX = -(dA X + dG)_I.
    """
    n_ge, t, raw = hard_raw(label, neighbour)
    mat = [atom_row(t, *line[2:]) for line in raw]
    piv, residual = echelon(mat, t)
    assert len(piv) == t-3
    dims = (n_ge, t//3, len(mat), len(piv), len(piv)+rank(residual))
    if label not in ("s1", "l2"):
        return dims, tuple(tuple(r.get(t+k, 0) for k in range(3)) for r in residual)
    X = [backsolve(piv, t, t+k) for k in range(3)]
    # Use x shifts of layers -1 and +1 around layer 0. Also test one
    # optional independent x displacement of Ge 25 for the short motif.
    directions = [(-1, None), (1, None)] if label == "l2" else [(-1, None), (0, 25)]
    for r, (a, b, i, j, g, d) in zip(mat, raw):
        for q, (n, atom) in enumerate(directions):
            def f(z):
                return int(z[0] == n and (atom is None or z[1] == atom))
            dd = (f(b)-f(a), 0, 0)
            dr = atom_row(t, i, j, g, dd)
            for k, v in enumerate(X):
                r[t+3+3*q+k] = dr[t+k] + sum(v[h]*x for h, x in dr.items() if h < t)
    piv2, residual2 = echelon(mat, t)
    assert set(piv) == set(piv2)
    for r in residual2:
        jet = tuple(tuple(r.get(t+3*i+k, 0) for k in range(3)) for i in range(3))
        if rank([dict(enumerate(v)) for v in jet]) == 3 and jet[0][0]:
            return dims, jet
    raise AssertionError("no first-variation witness")


def cross(x, y):
    return tuple(x[(i+1) % 3]*y[(i+2) % 3]-x[(i+2) % 3]*y[(i+1) % 3]
                 for i in range(3))


def link_rows(code, link, n, internal):
    """Rows for one chain. A body block carries t and omega, in that order.
    Integer keys are internal Cartesian triples. None denotes L*(yy,zz,yz).
    """
    u, v, g, ha, hb, x = link
    A, B = (n, u), (n+g[0], v)
    pos = atom_data(code)[0]

    def diff(a, b):
        i, ga = a
        j, gb = b
        return pg.distance_vector(*pos, i, j, c.add(gb, c.neg(ga)))

    left = (A, (u, c.neg(ha)), ZERO)
    right = (B, (v, c.add(x[-1][1], c.neg(hb))), g)

    def row(d, z):
        r = {}
        for i, (body_id, h, shift), sign in z:
            y = d + cross(diff(h, x[i]), d) if h is not None else d
            for k, f in enumerate(y):
                key = (body_id, k)
                r[key] = r.get(key, 0)+sign*f
            load = (d[1]*shift[1], d[2]*shift[2], d[1]*shift[2]+d[2]*shift[1])
            for k, f in enumerate(load):
                r[None, k] = r.get((None, k), 0)+sign*f
        return {k: v for k, v in r.items() if v}

    if len(x) == 3:
        for k in range(3):
            d = tuple(int(k == j) for j in range(3))
            yield row(d, [(1, left, -1), (1, right, 1)])
        yield row(diff(x[0], x[2]), [(0, left, -1), (2, right, 1)])
        return
    sides = [left]*2 + [(internal+3*i, None, ZERO) for i in range(len(x)-4)] + [right]*2
    for i, j in ([(k, k+2) for k in range(len(x)-2)] +
                 [(k, k+1) for k in range(1, len(x)-2)]):
        yield row(diff(x[i], x[j]), [(i, sides[i], -1), (j, sides[j], 1)])


def selected_rows(U, code_for, interior=False, load=False):
    """Incident rows with exterior fixed, or all links inside U."""
    t = 6*len(U)
    cols = {d: 6*i for i, d in enumerate(sorted(U))}
    raw = []
    for n in range(min(U)[0]-1, max(U)[0]+2):
        code = code_for(n)
        for link in links(code):
            u, v, g, ha, hb, x = link
            A, B = (n, u), (n+g[0], v)
            if interior and (A not in U or B not in U):
                continue
            if A not in U and B not in U:
                if U == soft_set():
                    assert (A[0] < 0) == (B[0] < 0)
                continue
            for row in link_rows(code, link, n, t):
                r = {}
                for (d, k), f in row.items():
                    if type(d) is int:
                        r[d+k] = f
                    elif d in cols:
                        r[cols[d]+k] = f
                    elif d is None and load:
                        r[-3+k] = f
                raw.append(r)
            t += 3*max(0, len(x)-4)
    return t, cols, raw


def soft_matrix(n, w=None):
    U = soft_set(n, -1 if w else 0)
    if w:
        assert w in W[3:] and n == 3
        U.add((0, w))
    return selected_rows(U, lambda j: single(w, 1) if w and j == 0 else BASE)


def short_plane():
    """The six-body system leaving out 57 gives a noise-independent direction.
    The old triangle (S,5,146) is rigid, so 57 can be continued rigidly
    whenever E e_y = omega_S x e_y.
    """
    code, U = hard_set("s1")
    get = lambda n: code
    t, _, mat = selected_rows(U, get, True)
    assert (t, len(mat), rank(mat)) == (42, 40, 39)
    triangle = layers({0: {0, 5, 146}})
    t, _, mat = selected_rows(triangle, get, True)
    assert (t, len(mat), rank(mat)) == (18, 12, 12)
    contacts = {(u, v, g) for u, v, g, a, b, x in links(code)
                if (0, u) in U and (g[0], v) == (-1, 57)}
    assert contacts == {(5, 57, (-1, 0, 0)), (0, 57, (-1, -1, 0))}
    assert all(g == ZERO for u, v, g, a, b, x in links(code)
               if (0, u) in triangle and (g[0], v) in triangle)
    U.remove((-1, 57))
    # Only the two deleted contacts reach an x layer different from 0.
    for u, v, g, a, b, x in links(code):
        if (0, u) in U and (g[0], v) in U:
            assert a[0] == b[0] == 0 and all(p[0] == 0 for i, p in x)
    t, cols, mat = selected_rows(U, get, True, True)
    side = atom_data(code)[0][0]
    s = cols[0, 0]
    assert (t, len(mat)) == (36, 32)
    # L omega_S x e_y - L E e_y = 0.
    mat += [{s+5: -side}, {-3: -1}, {s+3: side, -1: -1}]
    r = rank(({k: v for k, v in row.items() if k >= 0} for row in mat))
    assert r == t-3
    return t, len(mat), r, rank(mat)


def mode_bank():
    """Three homogeneous compact motions from the 2-centre free set."""
    t, cols, raw = soft_matrix(2)
    piv, residual = echelon(raw, t)
    assert len(piv) == len(raw) == t-3 and not residual
    result = []
    for j in range(t):
        if j in piv:
            continue
        z = backsolve(piv, t, free=j)
        assert all(sum(v*z[k] for k, v in row.items()) % P == 0 for row in raw)
        result.append({d: z[a:a+6] for d, a in cols.items()})
    return result


def target_matrix(T, modes):
    """Each selected Ge adds 8 equations and 6 rigid-body variables.
    Use four translates of the mode bank per occupied layer, shared once.
    """
    starts = sorted({n+k for n, w in T for k in (-1, 0, 1, 2)})
    extra = {c: 6*len(T)+len(modes)*j for j, c in enumerate(starts)}
    for i, (n, w) in enumerate(T):
        for link in links(LONG):
            u, v, g = link[:3]
            if v != w:
                continue
            for row in link_rows(LONG, link, n-g[0], 0):
                r = {}
                for (d, k), f in row.items():
                    if d is None:
                        continue
                    if d == (n, w):
                        r[6*i+k] = f
                        continue
                    assert d == (n-g[0], u)
                    for a, p in extra.items():
                        for j, m in enumerate(modes):
                            z = m.get((d[0]-a, u))
                            if z is not None:
                                r[p+j] = r.get(p+j, 0)+f*z[k]
                yield r


def reduced_targets():
    """The two residual equations of an edit, indexed by mode shift and axis."""
    modes = mode_bank()
    out = {}
    for w in W[:3]:
        for u, v, g, a, b, x in links(LONG):
            if v == w:
                # These are all the possible origins of a mode meeting an
                # endpoint of this edit, even if some entries happen to vanish.
                origins = {-g[0]-j for j, i in soft_set(2) if i == u}
                assert origins <= {-1, 0, 1, 2}
        raw = list(target_matrix([(0, w)], modes))
        piv, res = echelon(raw, 6)
        assert len(raw) == 8 and len(piv) == 6 and len(res) == 2
        out[w] = [{((j-6)//3-1, (j-6) % 3): x for j, x in row.items()} for row in res]
    return out


def reduced_rank(T, out):
    raw = [{3*(n+h)+k: x for (h, k), x in row.items()} for n, w in T for row in out[w]]
    return rank(raw)


def verify_clusters():
    out = reduced_targets()
    counts = Counter()
    bad = ((0, 117), (0, 252), (0, 366), (1, 117))
    for k in (1, 2, 3, 4):
        sites = list(product(range(3*(k-1)+1), W[:3]))
        for T in combinations(sites, k):
            if T[0][0] != 0 or any(v[0]-u[0] > 3 for u, v in zip(T, T[1:])):
                continue
            assert reduced_rank(T, out) == 2*k-int(T == bad), T
            counts[k] += 1
    paired = tuple(reduced_rank(list(product((0, gap), W[:3])), out) for gap in (1, 2, 3))
    return tuple(counts[k] for k in (1, 2, 3, 4)), paired


def determinant(rows):
    a, b, d = rows
    return pg.dot(a, cross(b, d)) % P
