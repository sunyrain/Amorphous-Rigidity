"""Necessary conditions for ANY valence-limited load path in a periodic cell.

All distances, translations, flow cuts and messages after candidate search
are integral.  See GESE_FORCE_PATHS.md for proofs and the genericity caveat.
"""
import argparse
from collections import defaultdict
from csv import DictReader, DictWriter
from fractions import Fraction
from math import gcd, lcm
import json
from pathlib import Path

def inputs():
    if __package__:
        from . import gese_md_elastic as raw
        from .gese_evidence_atoms import frames
    else:
        import gese_md_elastic as raw
        from gese_evidence_atoms import frames
    return raw, frames

DATA = Path(__file__).with_name('data') / 'gese_force_paths.csv'
DUAL = DATA.with_suffix('.json')
ZERO = (0, 0, 0)


def add(a, b):
    return a[0]+b[0], a[1]+b[1], a[2]+b[2]


def neg(a):
    return -a[0], -a[1], -a[2]


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def span(gains):
    """Rank over Q, no floating point."""
    a = b = ZERO
    for v in gains:
        if a == ZERO:
            a = v
        elif b == ZERO:
            b = cross(a, v)
        elif sum(i*j for i, j in zip(v, b)):
            return 3
    return 2 if b != ZERO else int(a != ZERO)


def contacts(tab, species, cutoff):
    """Require Se degree <=2 later. No Ge-Ge candidates in these examples."""
    # 4+5+4 covers any Se shared by two adjacent local stars, even
    # if their bonds were selected independently in a larger supercell.
    assert min(tab.box) > 13*cutoff
    out = []
    for i, j in tab.ij[:tab.count(cutoff)].tolist():
        assert not (species[i] and species[j])
        g = -((2*(tab.x[j]-tab.x[i])+tab.box)//(2*tab.box))
        out.append((i, j, tuple(map(int, g))))
    return out


def ge_se_max(edges, species):
    """Exact maximum # heteropolar bonds with both 4/2 caps, no lower quotas."""
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_flow, breadth_first_order
    n = len(species)
    arcs = [(n, i, 4) if ge else (i, n+1, 2) for i, ge in enumerate(species)]
    for i, j, _ in edges:
        if species[i] != species[j]:
            arcs.append((i, j, 1) if species[i] else (j, i, 1))
    r, c, w = map(np.array, zip(*arcs))
    a = csr_matrix((w, (r, c)), shape=(n+2, n+2))
    res = maximum_flow(a, n, n+1)
    f = res.flow
    assert not (f+f.T).nnz
    volume = np.asarray(f.sum(axis=1)).ravel().tolist()
    H = int(res.flow_value)
    assert volume == [0]*n+[H, -H]
    graph = a-f
    assert (graph.data >= 0).all()
    graph.eliminate_zeros()
    seen = set(breadth_first_order(graph, n, return_predecessors=False))
    assert n+1 not in seen
    assert sum(z for i, j, z in arcs if i in seen and j not in seen) == H
    return H


def se_limits(edges, species, qmin):
    """Only cap Se. For each SSS count optimize total and Ge-Se separately.

    The Se-only graph in this data has small connected components.  Dynamic
    programming on their edge frontiers avoids any floating point solver.
    """
    adj = {i: [] for i, ge in enumerate(species) if not ge}
    deg_ge = dict.fromkeys(adj, 0)
    for i, j, _ in edges:
        if species[i] or species[j]:
            deg_ge[j if species[i] else i] += 1
        else:
            adj[i].append(j)
            adj[j].append(i)

    def update(values, key, t, h):
        a, b = values.get(key, (-1, -1))
        values[key] = (max(t, a), max(h, b))

    def component(vs):
        # In processing order, retain chosen degrees only on future vertices.
        pending = {((), 0): (0, 0)}
        visited = set()
        for v in vs:
            visited.add(v)
            for w in adj[v]:
                if w in visited:
                    continue
                nxt = pending.copy()  # omit vw
                for (occupancy, q), (total, hetero) in pending.items():
                    deg = dict(occupancy)
                    if max(deg.get(v, 0), deg.get(w, 0)) >= 2:
                        continue
                    deg[v], deg[w] = deg.get(v, 0)+1, deg.get(w, 0)+1
                    update(nxt, (tuple(sorted(deg.items())), q), total+1, hetero)
                pending = nxt
            nxt = {}
            for (occupancy, q), (total, hetero) in pending.items():
                deg = dict(occupancy)
                s = deg.pop(v, 0)
                h = min(2-s, deg_ge[v])
                update(nxt, (tuple(sorted(deg.items())), q+(s == 2)),
                       total+h, hetero+h)
            pending = nxt
        assert all(not u for u, q in pending)
        return {q: v for (u, q), v in pending.items()}

    seen = set()
    opt = {0: (0, 0)}
    largest = 0
    for i in adj:
        if i in seen:
            continue
        vs = [i]
        seen.add(i)
        for u in vs:
            for v in adj[u]:
                if v not in seen:
                    vs.append(v)
                    seen.add(v)
        largest = max(largest, len(vs))
        local = component(vs)
        nxt = {}
        for q, (t, h) in opt.items():
            for r, (a, b) in local.items():
                update(nxt, q+r, t+a, h+b)
        opt = nxt
    return dict(Se_ends=sum(min(2, deg_ge[i]+len(adj[i])) for i in adj),
                Se_largest=largest, Se_max=max(t for t, h in opt.values()),
                H2=max(h for t, h in opt.values()), SSS_max=max(opt),
                Se_max_q=max((t for q, (t, h) in opt.items() if q >= qmin),
                             default=-1),
                H2_q=max((h for q, (t, h) in opt.items() if q >= qmin),
                         default=-1))


def make_routes(edges, species):
    """All simple Ge-(Se)_l-Ge paths with 1 <= l <= 4."""
    adj = defaultdict(list)
    for i, j, g in edges:
        adj[i].append((j, g))
        adj[j].append((i, neg(g)))
    out = []

    def grow(path, gain):
        for j, label in adj[path[-1]]:
            if j in path:
                continue
            p, g = path+(j,), add(gain, label)
            if species[j]:
                if j > p[0]:
                    assert len(p) >= 3
                    out.append((p, g))
            elif len(p) < 6:
                grow(p, g)

    for i, flag in enumerate(species):
        if flag:
            grow((i,), ZERO)
    return out


def graph(routes):
    """Parallel routes share the same translation since 10*cutoff < Lmin."""
    adj = defaultdict(dict)
    for p, g in routes:
        i, j = p[0], p[-1]
        assert i < j and adj[i].get(j, g) == g
        adj[i][j] = g
        adj[j][i] = neg(g)
    return adj


def summary(routes):
    a = graph(routes)
    pos, gains = {}, []
    largest = wrap_vertices = wrap_pairs = 0
    for i in a:
        if i in pos:
            continue
        q, h = [i], []
        pos[i] = ZERO
        for j in q:
            for k, label in a[j].items():
                y = add(pos[j], label)
                if k not in pos:
                    pos[k] = y
                    q.append(k)
                elif y != pos[k]:
                    h.append(add(y, neg(pos[k])))
        largest = max(largest, len(q))
        if h:
            wrap_vertices += len(q)
            wrap_pairs += sum(len(a[v]) for v in q)//2
            gains.extend(h)
    basis = []
    for v in gains:
        if span(basis+[v]) > len(basis):
            den = gcd(*v) * (1 if next(z for z in v if z) > 0 else -1)
            basis.append(tuple(z//den for z in v))
        if len(basis) == 3:
            break
    h = len(basis)
    return dict(routes=len(routes), pairs=sum(map(len, a.values()))//2,
                Ge_touched=len(a), largest=largest, h=h,
                basis='|'.join(' '.join(map(str, v)) for v in basis),
                wrap_Ge=wrap_vertices, wrap_pairs=wrap_pairs)


def winding_balls(routes, d):
    """Count centres with a winding in the INDUCED radius-d graph."""
    a = graph(routes)

    def winding(i):
        pos, q = {i: ZERO}, [(i, 0)]
        for j, depth in q:
            for k, label in a[j].items():
                y = add(pos[j], label)
                if k in pos:
                    if pos[k] != y:
                        return True
                elif depth < d:
                    pos[k] = y
                    q.append((k, depth+1))
        return False

    return sum(winding(i) for i in a)


def stars(routes, cap):
    """Local disjoint choices.  cap=0 allows all Ge coordinations."""
    masks = [sum(1 << v for v in p[1:-1]) for p, _ in routes]
    pool = defaultdict(list)
    for k, (p, _) in enumerate(routes):
        pool[p[0]].append((k, p[-1], 7-len(p)))
        pool[p[-1]].append((k, p[0], 7-len(p)))
    out = []
    for i, row in pool.items():

        def grow(start, strength, selected, used, nbrs):
            if strength >= 7 and len(nbrs) >= 2:
                # Each leg holds the other endpoint, clipped weight,
                # shared route IDs and all Se used OUTSIDE the shared leg.
                legs = tuple((j, w, bundle, used ^ common)
                             for j, (w, bundle, common) in nbrs.items())
                out.append((i, strength, selected, used, legs))
            if cap and len(selected) >= cap:
                return
            for t in range(start, len(row)):
                k, j, weight = row[t]
                if masks[k] & used:
                    continue
                w, bundle, common = nbrs.get(j, (0, (), 0))
                if w == 6:
                    continue
                z = min(6, w+weight)
                new = z, bundle+(k,), common | masks[k]
                grow(t+1, strength+z-w, selected+(k,), used | masks[k],
                     {**nbrs, j: new})
        grow(0, 0, (), 0, {})
    return out


def step(states, messages):
    """One synchronous level. No prior assumption of mutual compatibility."""
    back = defaultdict(list)
    for (i, s, _, used, legs), penalty in zip(states, messages):
        for j, _, bundle, _ in legs:
            back[i, bundle].append((s-penalty.get(j, 0), used))
    for row in back.values():
        row.sort(reverse=True)

    new, penalties = [], []
    for state in states:
        i, s, _, used, legs = state
        loss, diff = 0, {}
        for j, w, bundle, other in legs:
            best = next((v for v, mask in back[j, bundle]
                         if not (other & mask)), None)
            if best is None:
                break
            diff[j] = max(0, 6+w-best)
            loss += diff[j]
            if s-loss < 7:
                break
        else:
            new.append(state)
            penalties.append({j: loss-x for j, x in diff.items()})
    return new, penalties


def prune(states, depth):
    """Recompute from level zero after every elimination."""
    passes = 0
    while True:
        messages = [{}]*len(states)
        for _ in range(depth):
            passes += 1
            new, messages = step(states, messages)
            if len(new) < len(states):
                states = new
                break
        else:
            return states, passes


def terminal(routes, cap=4, depth=3):
    """Surviving unions are necessary supersets only. Stop if ball test fails."""
    active = routes
    states = None
    for d in range(depth+1):
        passes = 0
        if d:
            count = winding_balls(active, d)
            if count:
                yield dict(stage=d, status='ball_stop', bad_balls=count,
                           states=len(states or []), passes=0, **summary(active)), states
                return
            if states is None:
                states = stars(routes, cap)
            states, passes = prune(states, d)
            keep = {k for _, _, ids, _, _ in states for k in ids}
            active = [routes[k] for k in sorted(keep)]
        stats = summary(active)
        status = 'excluded' if stats['h'] == 0 else 'open'
        yield dict(stage=d, status=status, bad_balls=0,
                   states=len(states or []), passes=passes, **stats), states
        if status == 'excluded':
            return


def screen(routes, cap=4, depth=3):
    for stats, _ in terminal(routes, cap, depth):
        yield stats


def dual_keys(states):
    vertices = sorted({i for i, *_ in states})
    bundles = sorted({b for *_, legs in states for _, _, b, _ in legs})
    return vertices, bundles


def find_dual(routes, states, axis):
    """Numerical search only. The result is always checked separately."""
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.optimize import linprog
    vertices, bundles = dual_keys(states)
    n = len(bundles)
    offset = {v: 2*n+i for i, v in enumerate(vertices)}
    variable = {b: k for k, b in enumerate(bundles)}
    rows = []
    rhs = []
    for i, s, _, _, legs in states:
        row = {}
        for j, w, b, _ in legs:
            k = variable[b]
            row[k] = 1 if i < j else -1
            row[n+k] = 1
        rows.append(row)
        rhs.append(12-s)
    for k, b in enumerate(bundles):
        p, g = routes[b[0]]
        for sign in (-1, 1):
            rows.append({n+k: -1, offset[p[0]]: sign, offset[p[-1]]: -sign})
            rhs.append(-sign*6*g[axis])
    obj = np.r_[np.zeros(n), np.ones(n), np.zeros(len(vertices))]
    i, j, x = zip(*((i, k, a) for i, row in enumerate(rows)
                    for k, a in row.items()))
    A = csr_matrix((x, (i, j)), shape=(len(rows), len(obj)))
    result = linprog(obj, A, rhs, bounds=(None, None), method='highs')
    if not result.success:
        return None
    vals = [Fraction(x).limit_denominator(10**6)
            for x in [*result.x[:n], *result.x[2*n:]]]
    den = lcm(*(x.denominator for x in vals))
    return [den]+[int(x*den) for x in vals]


def verify_dual(routes, states, axis, certificate):
    """Input is denominator, antisymmetric tolls, then scalar potentials."""
    vertices, bundles = dual_keys(states)
    assert all(type(x) is int for x in certificate)
    den = certificate[0]
    assert den > 0 and len(certificate) == 1+len(bundles)+len(vertices)
    cost = dict(zip(bundles, certificate[1:]))
    height = dict(zip(vertices, certificate[1+len(bundles):]))
    for i, s, _, _, legs in states:
        slack = (12-s)*den
        for j, _, bundle, _ in legs:
            p, g = routes[bundle[0]]
            assert (p[0], p[-1]) == (min(i, j), max(i, j))
            sign = 1 if i < j else -1
            slack -= sign*cost[bundle]
            slack -= abs(6*den*sign*g[axis]+height[i]-height[j])
        assert slack >= 0
    return max(height.values())-min(height.values())


def run(label, frame, tab, species, cutoff, caps, depth, proofs=None, search=False):
    edges = contacts(tab, species, cutoff)
    routes = make_routes(edges, species)
    info = dict(label=label, frame=frame, cutoff=cutoff, contacts=len(edges),
                ge_se=sum(int(species[i] != species[j]) for i, j, _ in edges),
                H42=ge_se_max(edges, species))
    for cap in caps:
        result = list(terminal(routes, cap, depth))
        for row, _ in result[:-1]:
            yield dict(**info, Ge_cap=cap, **row, dual='')
        last, states = result[-1]
        outcome = ''
        if proofs is not None and last['h'] and states is not None:
            key = f'{label}-{frame}-{cutoff}-{cap}'
            if search:
                proofs[key] = [find_dual(routes, states, i) for i in range(3)]
            assert len(proofs[key]) == 3
            success = []
            for axis, cert in enumerate(proofs[key]):
                if cert is not None:
                    verify_dual(routes, states, axis, cert)
                    success.append('xyz'[axis])
            outcome = ''.join(success) or '-'
        yield dict(**info, Ge_cap=cap, **last, dual=outcome)


def cases(archive, proofs, search):
    raw, frames = inputs()
    x, ge = raw.centres()
    for label, box in [('RMC', raw.REPORTED), ('RMC_image', raw.IMAGE_MODE)]:
        tab = raw.PairTable(x, box, 3_100_000)
        for cutoff in (2_750_000, 2_893_350, 2_900_000, 3_000_000,
                       3_000_003, 3_001_000, 3_025_000, 3_100_000):
            caps = [4, 0] if cutoff in (3_000_000, 3_000_003) else [4]
            if cutoff == 3_100_000:
                caps = [0]
            depth = 7 if cutoff > 3_000_003 else 3
            yield from run(label, 1, tab, ge, cutoff, caps, depth, proofs, search)
    if archive:
        for name, frame, box, xyz, ge in frames(archive):
            if name != '40Se60':
                break
            tab = raw.PairTable(xyz, box, 2903)
            for cutoff in (2900, 2903):
                yield from run('MD40', frame, tab, ge, cutoff, [0], 7, proofs, search)


def structure():
    raw, _ = inputs()
    x, ge = raw.centres()
    for label, box in [('RMC', raw.REPORTED), ('RMC_image', raw.IMAGE_MODE)]:
        tab = raw.PairTable(x, box, 3_100_000)
        for cutoff in (2_750_000, 2_893_350, 2_900_000, 3_000_000, 3_025_000, 3_100_000):
            e = contacts(tab, ge, cutoff)
            yield dict(label=label, cutoff=cutoff, **se_limits(e, ge, 701))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--md', type=Path, help='Materials Cloud traj.zip')
    parser.add_argument('--structure', action='store_true', help='Se-only structural bounds')
    parser.add_argument('--out', type=Path, help='write a new CSV instead of checking')
    args = parser.parse_args()
    proofs = {} if args.out or args.structure else json.loads(DUAL.read_text())
    rows = list(structure() if args.structure else cases(args.md, proofs, bool(args.out)))
    if args.out:
        with args.out.open('w', newline='') as fp:
            writer = DictWriter(fp, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        if not args.structure:
            args.out.with_suffix('.json').write_text(json.dumps(proofs, separators=(',', ':'))+'\n')
    else:
        source = DATA.with_name('gese_force_paths_structure.csv') if args.structure else DATA
        with source.open() as fp:
            reference = [r for r in DictReader(fp) if args.md or r['label'] != 'MD40']
        assert [{k: str(v) for k, v in row.items()} for row in rows] == reference
    print('Verified stages:', len(rows))


if __name__ == '__main__':
    main()
