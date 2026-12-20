"""Exact Q/P hard-end certificate for GENERIC_ONSET.md.

Run from the project root using python3 -B checks/generic_onset.py.
Only the Python standard library and a C++17 compiler are needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, isqrt
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research import matched_patch as mp  # noqa: E402

DIMS = (8, 7, 8)
ORDER = (11, 5, 6, 7, 17, 8, 0, 2, 13, 1, 4, 9, 16, 3, 10, 14, 15, 12)
ZERO = (0, 0, 0)
UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def lifted_graph():
    """Only actual, unwrapped body vertices and complete short chains."""
    a, b, c = DIMS
    sites = {}
    for i in sorted(mp.m.BODIES - {7, 50}):
        x, y, z = range(a - 1), range(b - 1), range(1, c)
        if i == 0:
            x, y, z = range(a), range(b), range(c)
        if i in (3, 8, 9, 13, 28, 37, 42, 56, 60):
            y = range(b)
        if i in (6, 15, 24, 32, 33, 47):
            x, y = range(a), range(b)
        if i == 23:
            y = range(1, b)
        if i == 57:
            x = range(-1, a - 2)
        if i == 58:
            x, y = range(-1, a - 1), range(b)
        sites[i] = set(product(x, y, z))
    vertices = {v: k for k, v in enumerate(
        (z, i) for i in sites for z in sorted(sites[i]))}
    edges = []
    weights = Counter()
    for code in (mp.P, mp.Q):
        assert all(max(map(abs, g)) <= 1 for i, j, g, rows in mp.local_check(code)[1])
    for i, j, g, rows in mp.local_check(mp.P)[1]:
        if i not in sites or j not in sites:
            continue
        for z in sorted(sites[i]):
            w = mp.c.add(z, g)
            if w not in sites[j]:
                continue
            edges.append((vertices[z, i], vertices[w, j], len(rows)))
            if (i, j) in ((6, 32), (32, 56)):
                assert g == ZERO and len(rows) == 4
                weights[z] += 1
    assert (len(vertices), sum(r for _, _, r in edges)) == (10983, 66101)
    assert set(weights) == set(product(range(a), range(b), range(1, c)))
    assert all(v == 2 - int(z[0] == a - 1) for z, v in weights.items())
    assert Counter(weights.values()) == {2: 343, 1: 49}
    return vertices, edges, weights


def pairs(axis):
    """Pairs of local indices referring to exactly the same physical anchor."""
    d = ZERO if axis < 0 else UNIT[axis]
    points = []
    for a, b, c in product(range(3), range(2), range(3)):
        x = 2*a + 1 + (1 if axis in (-1, 0) else b)
        z = 2*c + 1 + (1 if axis == 2 else b)
        y = 2*b + 2 + int(axis == 1 and a + c >= 2)
        points.append((x, y, z))
    assert len(set(points)) == len(ORDER)
    for i in ORDER:
        yield points[i], mp.t.minus(points[i], d)
    final = (2, 3, 2)
    yield final, mp.t.minus(final, d)


def kernel_certificate(vertices, edges):
    prime = 65521
    assert all(prime % k for k in range(2, isqrt(prime) + 1))
    tests = [(-1, 0), (0, 0), (1, 2), (2, 0)]
    lines = [f"{len(vertices)} {len(edges)} {len(tests)}"]
    lines.extend(f"{i} {j} {c}" for i, j, c in edges)
    for axis, cap in tests:
        anchors = list(pairs(axis))
        lines.append(f"{len(anchors)} {cap}")
        lines.extend(f"{vertices[x, 0]} {vertices[y, 0]}" for x, y in anchors)
    with tempfile.TemporaryDirectory() as d:
        executable = Path(d) / 'generic_onset'
        subprocess.run(['c++', '-std=c++17', '-O3',
                        str(ROOT / 'research/generic_onset.cpp'),
                        '-o', str(executable)], check=True)
        data = subprocess.check_output([str(executable)],
                                       input='\n'.join(lines)+'\n', text=True)
    numbers = [tuple(map(int, line.split())) for line in data.splitlines()]
    assert numbers == [
        (10983, 66101, 65886, 215),
        (1, 4002, 4001, 18),
        (1, 3928, 3927, 18),
        (1, 7982, 7981, 18),
        (1, 3625, 3624, 18),
    ], numbers
    print('bodies, rows, rank, stress dimension', *numbers[0])
    for (axis, cap), (_, leaves, _, depth) in zip(tests, numbers[1:]):
        print('shift', ZERO if axis < 0 else UNIT[axis],
              'cap', cap, 'leaves', leaves, 'depth', depth)


def path_and_tail(weights):
    offsets = {z[:2] for z in weights}
    Z = {(x-u, y-v) for x, y in offsets for u, v in offsets}
    G = set(product(range(-1, 2), repeat=2))
    B = {(x+u, y+v) for x, y in Z for u, v in G} - Z
    assert (len(Z), len(B)) == (195, 60)
    M = [[j for j, (a, b) in enumerate(B) if (x+a, y+b) not in Z | B]
         for x, y in B]
    v = [1] * len(B)
    for _ in range(6):
        v = [sum(v[j] for j in row) for row in M]
    assert min(v) > 0
    ratio = max(Fraction(sum(v[j] for j in row), v[i])
                for i, row in enumerate(M))
    assert ratio == Fraction(78017141569, 1948474628) < 41
    # Probability of reverting to Q is 69 / 1000.
    a, b = 69, 1000
    counts = Counter(weights.values())
    def binomial(n):
        return [comb(n, k)*a**k*(b-a)**(n-k) for k in range(n+1)]
    h = binomial(counts[2])
    k = binomial(counts[1])
    assert 215 - 3*70 > 2 and 215 - 3*71 == 2
    prob = Fraction(sum(c*sum(k[max(0, 71-2*i):]) for i, c in enumerate(h)),
                    b**len(weights))
    assert 41*prob < 1
    print('planar path ratio', ratio, 'failure', float(prob), '41q', float(41*prob))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions when checking this proof')
    vertices, edges, weights = lifted_graph()
    path_and_tail(weights)
    kernel_certificate(vertices, edges)
