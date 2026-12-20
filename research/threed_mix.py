"""Local certificates for independent three-dimensional Ge--Se substitutions.

Pure Python 3.9+. All three finite patches use independent body velocities
on the full three-dimensional lift. The soft test includes every incident
link, the two hard tests include only links with both endpoints selected.
"""
from array import array
from functools import lru_cache
import heapq
from itertools import combinations_with_replacement, product

if __package__:
    from . import layer_mix as m
else:
    import layer_mix as m

pg, c = m.pg, m.c
BASE, LONG, SHORT = m.BASE, m.LONG, m.SHORT
P, ZERO = m.P, m.ZERO
ACTIVE = {LONG: m.W[:3], SHORT: m.W[3:]}
NEIGHBOURS = tuple(x for x in product((-1, 0, 1), repeat=3) if sum(map(abs, x)) == 1)


def minus(a, b):
    return c.add(a, c.neg(b))


def event_owner(slot):
    w, offset = m.OWNS.get(slot, (None, 0))
    return w, (offset, 0, 0)


def independent_geometry():
    """An occurrence is indexed by all three integers, not only layer x."""
    for i, pair in enumerate(c.SPEC["paired"]+c.SPEC["short"]):
        assert tuple(pair[-1]) == ((1, 0, 0) if i == 1 else ZERO)
    L, initial = pg.coordinates(BASE)
    pos = []
    bonds = {None: [m.bonds_by_pair(BASE)]}
    for w in m.W:
        modes = bonds[w] = [m.bonds_by_pair(m.single(w, d)) for d in m.DIGITS[w]]
        for other in modes[1:]:
            for (i, j), g in set(modes[0].items()) ^ set(other.items()):
                assert event_owner(i)[0] == event_owner(j)[0] == w
                assert minus(event_owner(j)[1], event_owner(i)[1]) == g
    for i in range(c.N):
        w, _ = event_owner(i)
        choices = [initial[i]] if w is None else [
            m.atom_data(m.single(w, d))[0][1][i] for d in m.DIGITS[w]]
        pos.append(choices)
        # Each local star reads at most one 3D centre for each event type.
        nodes = {(i, ZERO)}
        for t in m.W:
            for d in m.DIGITS[t]:
                _, _, _, adj = m.atom_data(m.single(t, d))
                nodes.update(adj[i])
        seen = {(t, minus(h, a)) for j, h in nodes for t, a in [event_owner(j)] if t}
        assert len(seen) == len({t for t, z in seen})
    count = 0
    lo, hi, non = L**2, 0, L**2
    for i, j in combinations_with_replacement(range(c.N), 2):
        u, a = event_owner(i)
        v, b = event_owner(j)
        same = u is not None and u == v
        for d, e in product(m.DIGITS[u], m.DIGITS[v]):
            count += 1
            dd, g = pg.nearest(pos[i][d], pos[j][e], L)
            if i == j and g == ZERO:
                continue
            if same and d != e and g == minus(b, a):
                continue  # mutually exclusive states at this actual 3D centre
            edge = (bonds[u][d] if same and d == e else bonds[None][0]).get((i, j))
            if same and d != e:
                assert edge is None or edge == minus(b, a)
                edge = None
            if edge is None:
                non = min(non, dd)
            else:
                assert edge == g
                lo = min(lo, dd)
                hi = max(hi, dd)
    assert 2_300_000**2 <= lo <= hi <= 2_430_000**2 and non > 2_890_000**2
    xs = [x[0] for values in pos for x in values]
    assert max(xs)-min(xs) < 29*pg.U
    for code in [BASE, "111000", LONG, SHORT]:
        m.lr.rows(code)  # also checks star and balanced-patch ranks
    return count, lo, hi, non


@lru_cache(None)
def effective(code, prime=P):
    """One block of 5-ell equations per link after local Gaussian elimination.
    Local columns 0..5 and 6..11 refer to its two lifted bodies.
    """
    result = []
    for link in m.links(code):
        u, v, g, a, b, x = link
        A, B = (0, u), (g[0], v)
        assert A != B  # endpoint labels remain distinct in link_rows
        raw = []
        for row in m.link_rows(code, link, 0, 0):
            r = {}
            for (d, k), f in row.items():
                if d is None:
                    continue
                if type(d) is int:
                    r[d+k] = f
                elif d == A:
                    r[6+k] = f
                else:
                    assert d == B
                    r[12+k] = f
            raw.append(r)
        piv, res = m.echelon(raw, 6, prime)
        assert len(piv) == max(0, 3*(len(x)-4))
        assert len(res) == 7-len(x)
        result.append((u, v, g, [{k-6: f for k, f in r.items()} for r in res]))
    return tuple(result)


def event_ends(code, w):
    """Lifted old bodies whose velocities must be a common translation."""
    digit = 2 if code == LONG else 1
    changed = set(m.links(m.single(w, digit))) - set(m.links(BASE))
    assert all(v == w for u, v, g, a, b, x in changed)
    return {(c.neg(g), u) for u, v, g, a, b, x in changed}


def soft_set():
    """Finite internal velocity set. Every incident row is tested."""
    a, b, d = 4, 4, 4
    result = set()
    for i in m.BODIES:
        x, y, z = range(-1, a), range(-1, b), range(d+1)
        if i in (0, 5, 24, 25, 33, 47):
            x = range(a)
        if i in (9, 57, 58):
            x = range(-1, a-1)
        if i == 7:
            x = range(-1, a+1)
        if i in (0, 3, 6, 8, 9, 13, 15, 23, 24, 28, 32, 33, 42, 47, 58):
            y = range(b)
        if i in (25, 31, 38, 41):
            y = range(-1, b-1)
        if i in (0, 5, 57):
            z = range(d)
        if i in (31, 47, 58):
            z = range(1, d+1)
        for q in product(x, y, z):
            if i == 3 and q == (-1, 0, d):
                continue
            if i in (6, 15) and q[:2] == (-1, 0):
                continue
            if i == 7 and q[1] == -1 and q[0] in (-1, a):
                continue
            if i in (11, 21, 29, 37, 38, 41, 43, 50, 51, 56, 59, 60) and q[:2] == (-1, -1):
                continue
            if i in (11, 21, 35, 43, 46, 50, 51, 54, 59) and q[1:] == (b-1, 0):
                continue
            result.add((q, i))
    return result


def initial_inputs(U):
    """For every link class, put its two input sites in the central cube."""
    active = set()
    for u, v, g, _ in effective(BASE):
        q = tuple(1+max(-x, 0) for x in g)
        r = c.add(q, g)
        assert (q, u) in U or (r, v) in U
        active.update((q, r))
    return active


def low_free(code, U):
    active = initial_inputs(U)
    result = set()
    for w in ACTIVE[code]:
        for t, u in event_ends(code, w):
            result.add(t)
            for q, v in U:
                if v == u:
                    result.update(c.add(minus(t, q), a) for a in active)
    return result


def rigid_set(code):
    """Explicit boxes and boundary deletions. No search or random selection."""
    a, b, d = (6, 8, 5) if code == LONG else (3, 4, 3)
    V = sorted({v for pair in m.links(code) for v in pair[:2]})
    result = set()
    remove = {(2, 2): {31, 35, 46, 54}, (2, 1): {3, 8, 9, 13, 23, 28, 32, 42, 58, 252},
              (1, 2): {117}, (1, 1): {0, 7, 24, 33, 47}}
    for i in V:
        x, y, z = range(a-1), range(b-1), range(1, d)
        if i == 0:
            x, y, z = range(a), range(b), range(d)
        if i in (3, 6, 8, 9, 13, 15, 28, 32, 42, 126, 252):
            y = range(b)
        if i == 7:
            x, y = range(1, a), range(b)
        if i == 23:
            y = range(1, b)
        if i in (24, 33, 47):
            x, y = range(a), range(b)
        if i in (50, 59, 366) and code == LONG:
            z = range(1, d+1)
        if i == 57:
            x = range(-1, a-2)
        if i == 58:
            x, y = range(-1, a-1), range(b)
        if i == 117:
            x, z = range(a), range(1, d+1)
        if code == SHORT:
            if i in (7, 50):
                continue
            if i in (5, 146):
                x, z = range(a), range(d)
            if i == 25:
                x = range(a)
            if i == 57:
                x, z = range(-1, a-1), range(d)
        for q in product(x, y, z):
            if (i == 47 and q[:2] == (0, b-1)) or (i == 58 and q[:2] == (-1, b-1)):
                continue
            if code == LONG:
                corner = (a-q[0], b-q[1])
                if i in remove.get(corner, ()):
                    continue
            result.add((q, i))
    assert all((q, 0) in result for q in product((0, 1), repeat=3))
    return result


def high_stencil(code):
    """Sufficient active cells to freeze all positions and bonds of the patch."""
    U = rigid_set(code)
    _, ge, _, adj = m.atom_data(code)
    atoms = set()
    for i in ge:
        u, h = m.body(i)
        for q, v in U:
            if v == u:
                t = c.add(q, h)
                atoms.add((t, i))
                atoms.update((c.add(t, g), j) for j, g in adj[i])
    for u, v, g, a, b, x in m.links(code):
        for q, j in U:
            if j == u and (c.add(q, g), v) in U:
                t = c.add(q, a)
                atoms.update((c.add(t, h), i) for i, h in x)
    # The cutoff fixes every used bond as soon as its endpoints have
    # their active positions. All variable species are included as well.
    included = set()
    for q, i in atoms:
        w, h = event_owner(i)
        if w not in ACTIVE[code]:
            continue
        choices = {m.atom_data(m.single(w, k))[0][1][i] for k in m.DIGITS[w]}
        if i == w or len(choices) > 1:
            included.add(minus(q, h))
    return included


def neighbours(stencil, high=False):
    differences = {minus(a, b) for a in stencil for b in stencil}
    if high:
        differences = {c.add(d, h) for d in differences for h in (ZERO,)+NEIGHBOURS}
    return differences-{ZERO}


def degree(stencil, high=False):
    return len(neighbours(stencil, high))


def path_bound(stencil, high=False):
    """Weighted count of chordless paths, with exact integer arithmetic.

    State d is the preceding step. A next step e requires d+e to be
    neither zero nor an allowed one-step displacement.
    """
    offsets = neighbours(stencil, high)
    scale = 4*max(abs(x) for h in offsets for x in h)+1
    # Balanced integer encoding has no collisions even for sums of two steps.
    steps = sorted({(i*scale+j)*scale+k for i, j, k in offsets})
    assert len(steps) == len(offsets)
    prohibited = set(steps) | {0}
    allowed = [array("H", (j for j, e in enumerate(steps) if d+e not in prohibited)) for d in steps]
    w = [1]*len(steps)
    for _ in range(5):
        w = [sum(w[j] for j in row) for row in allowed]
    assert min(w) > 0
    z = [sum(w[j] for j in row) for row in allowed]
    upper = 1+max(x//y for x, y in zip(z, w))
    assert all(x < upper*y for x, y in zip(z, w))
    return upper



def patch_matrix(code, prime=P):
    """Rows of the finite free patch, permuted only for speed."""
    soft = code == BASE
    U = soft_set() if soft else rigid_set(code)
    return assemble_patch(U, effective(code, prime), soft)


def assemble_patch(U, links, soft):
    """Use every incident link for soft tests and internal links for rigid tests."""
    edges = []
    for q, i in sorted(U):
        for u, v, g, block in links:
            if i == u:
                b = (c.add(q, g), v)
                if soft or b in U:
                    edges.append(((q, i), b, block))
            if soft and i == v:
                a = (minus(q, g), u)
                if a not in U:
                    edges.append((a, (q, i), block))
    nbr = {u: set() for u in U}
    for u, v, r in edges:
        if u not in U or v not in U:
            continue
        nbr[u].add(v)
        nbr[v].add(u)
    queue = [(len(v), u) for u, v in nbr.items()]
    heapq.heapify(queue)
    perm = {}
    while queue:
        d, u = heapq.heappop(queue)
        if u in perm or len(nbr[u]) != d:
            continue
        perm[u] = 6*len(perm)
        for v in sorted(nbr[u]):
            nbr[v].update(nbr[u])
            nbr[v].remove(v)
            nbr[v].remove(u)
            heapq.heappush(queue, (len(nbr[v]), v))
    assert len(perm) == len(U)
    rows = []
    for a, b, block in edges:
        for row in block:
            rows.append({perm[a if k < 6 else b]+k % 6: x for k, x in row.items()
                         if (a if k < 6 else b) in U})
    rows.sort(key=min)
    return 6*len(U), rows


def sparse_rank(t, rows, prime=P):
    """Column queues with a shortest nonzero pivot. All arithmetic uses F_p."""
    queues = [[] for _ in range(t)]
    for row in rows:
        assert all(0 <= k < t and 0 < v < prime for k, v in row.items())
        if row:
            queues[min(row)].append(row)
    rank = 0
    for j, q in enumerate(queues):
        if not q:
            continue
        i = min(range(len(q)), key=lambda k: len(q[k]))
        pivot = q.pop(i)
        z = pow(pivot[j], -1, prime)
        pivot = {k: x*z % prime for k, x in pivot.items()}
        for r in q:
            w = r[j]
            for k, v in pivot.items():
                x = (r.get(k, 0)-w*v) % prime
                if x:
                    r[k] = x
                else:
                    r.pop(k, None)
            if r:
                queues[min(r)].append(r)
        q.clear()
        rank += 1
    return rank


def patch_rank(code, prime=P):
    t, rows = patch_matrix(code, prime)
    return t, len(rows), sparse_rank(t, rows, prime)
