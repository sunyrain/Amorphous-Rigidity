"""Smallest possible uniform upper bound on complete Ge stars at 3,600 contacts.

Integer proof for a necessary condition on a saturated cluster.  The larger
candidate set provides the upper bound.  A direct witness in the smaller
one gives the lower bound.  All indices here are zero based.
"""
import json
from collections import Counter, defaultdict
from hashlib import sha256

if __package__:
    from . import gese_valence_rank as rank
else:
    import gese_valence_rank as rank

gp = rank.gp

PATHS = ((154, 640, 1619, 272), (154, 1372, 386),
         (166, 808, 386), (166, 2853, 1203, 386),
         (272, 2370, 386), (166, 2575, 358),
         (272, 2002, 2785, 399), (358, 1379, 399), (358, 1823, 399))
ARMS = ((154, 1622), (272, 1961), (166, 2073), (358, 2431), (399, 1925))


def partitions(n):
    if n == 1:
        yield (0,)
        return
    for prefix in partitions(n-1):
        for last in range(max(prefix)+2):
            yield prefix+(last,)


def partition_bound(centers, links):
    """A negative value directly witnesses a violated partition."""
    pos = {v: k for k, v in enumerate(centers)}
    edges = [(pos[i], pos[j], w) for i, j, w in links]
    return min(sum(w for i, j, w in edges if q[i] != q[j])-6*max(q)
               for q in partitions(len(pos)))


def witness():
    bonds, routes, _ = rank.geometry(2883475)
    assert len(bonds) == 3509
    assert all((p, gp.ZERO) in routes for p in PATHS)
    assert all((i, j, gp.ZERO) in bonds for i, j in ARMS)
    s = [i for p in PATHS for i in p[1:-1]]+[j for i, j in ARMS]
    assert len(s) == len(set(s)) and min(s) >= 600
    deg, links = Counter(i for i, j in ARMS), Counter()
    for p in PATHS:
        i, j = p[0], p[-1]
        assert i < j < 600
        deg[i] += 1
        deg[j] += 1
        links[i, j] = min(6, links[i, j]+7-len(p))
    assert sorted(deg.values()) == [3, 4, 4, 4, 4, 4]
    assert sum(links.values()) == 30
    assert partition_bound(deg, [(i, j, w) for (i, j), w in links.items()]) == 0
    return tuple(sorted(v+1 for v in deg))


def viable(proof, bound, bonds, routes, adj, lower, tetra):
    """Discard impossible stars using a lower bound on the global deficit."""
    gen = rank.entries(routes, 0)
    den, price = proof['den'], proof['price']
    vertex, pair = rank.corrections(proof['blocks'], adj)
    other, _ = rank.unions(gen)
    upper = bound['max_integer']
    slack = 6*den-lower*(6*den-upper)
    deg = Counter(i for i, j, q in bonds)
    masks = [sum(1 << v for v in p[1:-1]) for p, _ in routes]
    slots, stars = {}, []
    for i, legs in gen():
        costs = {b: price[slots.setdefault((i, b, m & other[j, b]), len(slots))]
                 for j, w, b, m in legs}
        s = sum(w for _, w, _, _ in legs)
        loss = upper-vertex[i]-sum(costs.values())
        if loss > slack or s < 6:
            continue
        if tetra and (deg[i] < 4 or sum(len(b) for _, _, b, _ in legs) > 4):
            continue
        m = sum(masks[k] for _, _, b, _ in legs for k in b)
        stars.append((i, s, m, legs, loss, costs))
    assert len(slots) == len(price)

    # A genuine neighboring site must cover the same sublist. Its center
    # and the incident pair both consume some of the available slack.
    while True:
        index = defaultdict(list)
        for i, s, m, legs, loss, costs in stars:
            for j, w, b, o in legs:
                index[i, b].append((loss+costs[b], s, m))
        for row in index.values():
            row.sort()

        def keep(star):
            i, s, _, legs, loss, costs = star
            for j, w, b, o in legs:
                best = next((z for z, v, a in index[j, b]
                             if v+s-w >= 12 and not (a & o)), None)
                if best is None:
                    return False
                covered = pair[min(i, j), max(i, j)]
                addition = best+costs[b]-w*max(0, den-covered)
                assert addition >= 0
                loss += addition
            return loss <= slack
        new = [row for row in stars if keep(row)]
        if len(new) == len(stars):
            return [(i, legs) for i, s, m, legs, loss, costs in new]
        stars = new


def enumerate_upper(stars, routes, bonds, lower, upper):
    """Enumerate consistent lifted stars recursively, including cycles."""
    back = defaultdict(set)
    arcs = defaultdict(list)
    label = {}
    for i, j, q in bonds:
        label[i, j] = q
        label[j, i] = gp.sub(gp.ZERO, q)
    for k, (i, legs) in enumerate(stars):
        for j, w, b, _ in legs:
            resources = []
            for idx in b:
                p = routes[idx][0]
                if i > j:
                    p = p[::-1]
                assert p[0] == i and p[-1] == j
                x = gp.ZERO
                for a, z in zip(p, p[1:]):
                    x = gp.add(x, label[a, z])
                    if z != j:
                        resources.append((z, x))
                assert x == (routes[b[0]][1] if i < j
                             else gp.sub(gp.ZERO, routes[b[0]][1]))
            arcs[k].append((j, x, b, w, resources))
            back[i, b].add(k)
    calls, complete, passed, margin = Counter(), Counter(), Counter(), Counter()

    def visit(start, chosen, pending, pairs, se):
        calls[len(chosen)] += 1
        if not pending:
            n = len(chosen)
            if n >= lower:
                complete[n] += 1
                if sum(w for i, j, w in pairs) >= 6*(n-1):
                    passed[n] += 1
                    a = partition_bound(chosen, pairs)
                    margin[a] += 1
                    assert a < 0, (chosen, pairs)
            return
        v = min(pending, key=lambda t: len(pending[t]))
        i, x = v
        for k in sorted(pending[v]):
            # Translate a smallest-index star to the origin.
            if k < start:
                continue
            rest = pending.copy()
            del rest[v]
            used, add = set(), []
            for j, q, b, w, resources in arcs[k]:
                u = (j, gp.add(x, q))
                if u in chosen:
                    if chosen[u] not in back[j, b]:
                        break
                    continue
                possible = back[j, b]
                if u in rest:
                    possible = possible & rest[u]
                if not possible:
                    break
                rest[u] = possible
                if len(chosen)+1+len(rest) > upper:
                    break
                res = {(z, gp.add(x, shift)) for z, shift in resources}
                if not res.isdisjoint(se):
                    break
                assert res.isdisjoint(used)
                used.update(res)
                add.append((v, u, w))
            else:
                chosen[v] = k
                visit(start, chosen, rest, pairs+add, se | used)
                del chosen[v]
    for start, (i, _) in enumerate(stars):
        visit(start, {}, {(i, gp.ZERO): {start}}, [], set())
    return dict(stars=len(stars), visited=calls.total(), closed=dict(complete),
                count_ok=dict(passed), deficits=dict(margin))


def run(base=rank.DATA):
    assert __debug__, 'integer checks require assertions'
    cases = json.loads((base/'rank_certificate.json').read_text())
    proof, = (z for z in cases if z['cutoff'] == 2893350 and not z['cap'])
    assert proof.get('depth', 0) == 0
    bonds, routes, adj = rank.geometry(2893350)
    assert len(bonds) == 3600
    assert proof['sha256'] == sha256(repr(routes).encode('ascii')).hexdigest()
    for cut, b in ((2883475, rank.geometry(2883475)[0]), (2893350, bonds)):
        assert set(b) == set(rank.geometry(cut, True)[0])
    bound = rank.verify(rank.entries(routes, 0), routes, adj, proof)
    assert bound['free_cap'] == 8
    out = []
    for lo, hi, tetra in ((7, 8, False), (6, 6, True)):
        pool = viable(proof, bound, bonds, routes, adj, lo, tetra)
        out.append(enumerate_upper(pool, routes, bonds, lo, hi))
    return witness(), out


if __name__ == '__main__':
    print(run())
