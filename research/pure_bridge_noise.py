"""Rational certificates for PURE_BRIDGE_NOISE.md, with no numerical library."""
from collections import defaultdict, deque
from itertools import combinations, product
from math import isqrt

PAIRS = tuple(combinations(range(4), 2))
E = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
A = E[0]
B = E[1:] + ((1, 1, 1, 1),)


def wedge(x, y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i, j in PAIRS)


def combinations_vector(columns, k):
    """Pluecker coordinates for k=2 or 3 column vectors."""
    if k == 2:
        x, y = columns
        return tuple(x[i]*y[j]-x[j]*y[i]
                     for i, j in combinations(range(len(x)), 2))
    assert k == 3
    a, b, c = columns
    return tuple(a[i]*(b[j]*c[l]-b[l]*c[j])
                 - b[i]*(a[j]*c[l]-a[l]*c[j])
                 + c[i]*(a[j]*b[l]-a[l]*b[j])
                 for i, j, l in combinations(range(len(a)), 3))


def rank(rows, prime=1009):
    """Exact rank by sparse pivoting. Copies of sparse rows are consumed."""
    assert prime > 1 and all(prime % n for n in range(2, isqrt(prime)+1))
    rows = [{j: a % prime for j, a in row.items() if a % prime}
            for row in rows]
    support = defaultdict(set)
    bins = [deque() for _ in range(64)]

    def give(i):
        if rows[i]:
            bins[min(63, len(rows[i]))].append(i)

    for i, v in enumerate(rows):
        for j in v:
            support[j].add(i)
        give(i)
    pivots = 0
    while True:
        for size in range(1, 64):
            q = bins[size]
            while q and min(63, len(rows[q[0]])) != size:
                q.popleft()
            if q:
                break
        else:
            return pivots
        i = q.popleft()
        v, rows[i] = rows[i], {}
        col = min(v, key=lambda j: (len(support[j]), j))
        inv = pow(v[col], -1, prime)
        pivots += 1
        for j in v:
            support[j].remove(i)
            v[j] = (inv*v[j]) % prime
        for z in support.pop(col):
            w = rows[z]
            coeff = w.pop(col)
            for j, a in v.items():
                if j == col:
                    continue
                x = (w.get(j, 0)-coeff*a) % prime
                if x:
                    if j not in w:
                        support[j].add(z)
                    w[j] = x
                else:
                    del w[j]
                    support[j].remove(z)
            give(z)


def bridge_spans(prime=1009):
    """Spans of all t-fold minors of the 2- and 3-column bridge spaces."""
    points = [(1,)+p for p in product((-1, 0, 1), repeat=3)]
    pair = [(wedge(A, y), wedge(x, B[0]), wedge(x, y))
            for x, y in product(points, repeat=2)]
    ans = []
    for q in (2, 3):
        levels = []
        for t in range(1, q+1):
            def vectors():
                for triple in pair:
                    for seq in combinations(triple[:q], t):
                        coeffs = seq[0] if t == 1 else combinations_vector(seq, t)
                        yield dict(enumerate(coeffs))
            levels.append(rank(vectors(), prime))
        ans.append(tuple(levels))
    return tuple(ans)


def fourform(u, v, w):
    """w is a vector in exterior degree two, coordinates in PAIRS order."""
    t = wedge(u, v)
    return sum(w[i]*t[5-i]*sign for i, sign in
               enumerate((1, -1, 1, 1, -1, 1)))


def one_bridge(prime=1009):
    """Dimension of the bidegree (1,1) kernel of the three axis equations."""
    rows = defaultdict(dict)
    for i, j in product(range(4), repeat=2):
        for d in range(6):
            unit = [int(k == d) for k in range(6)]
            col = 6*(4*i+j)+d
            for h in range(4):
                # X_i Y_j X_h, X_i Y_j Y_h
                rows[0, tuple(sorted((i, h))), j][col] = fourform(A, E[h], unit)
                rows[2, i, tuple(sorted((j, h)))][col] = fourform(E[h], B[0], unit)
                for l in range(4):
                    z = rows[1, tuple(sorted((i, h))), tuple(sorted((j, l)))]
                    z[col] = z.get(col, 0)+fourform(E[h], E[l], unit)
    return rank(rows.values(), prime)


def local_wrenches(u, v, center, other, i, j):
    """Seven generators evaluated on local basis vectors u, v."""
    a, b, c = wedge(center, v), wedge(u, other), wedge(u, v)
    result = [[0]*6 for _ in range(7)]
    for k in range(6):
        result[0][k] = c[k] - (i == 0)*a[k] - (j == 1)*b[k]
        if i:
            result[i][k] = a[k]
        if j != 1:
            result[(4, None, 5, 6)[j]][k] = b[k]
    return result


def fixed_bridge():
    # The unvaried fourth bridge has two fixed non-collinear arms.
    y = tuple((7+19*i**3+5*3**(1+i)) % 29+1 for i in range(4))
    x = tuple(z*z % 79 for z in y)
    return (wedge(A, y), wedge(B[3], x), wedge(y, x))


def triple_rows():
    """Rows of the equilibrium polynomial, any consistent wedge sign works."""
    other = fixed_bridge()
    terms = []
    for e in range(3):
        bs = [A, B[e]]+[b for b in B[:3] if b != B[e]]
        terms.append([local_wrenches(bs[i], bs[j], A, B[e], i, j)
                      for i, j in product(range(4), repeat=2)])
    for word in product(range(16), repeat=3):
        for k in range(6):
            row = {}
            for e, s in enumerate(word):
                i, j = word[:e]+word[e+1:]
                start = 7*(256*e+16*i+j)
                for a, col in enumerate(terms[e][s]):
                    if col[k]:
                        row[start+a] = col[k]
            start = 3*7*256+3*(256*word[0]+16*word[1]+word[2])
            for a, col in enumerate(other):
                if col[k]:
                    row[start+a] = col[k]
            yield row


def triple_rank(prime=1009):
    return rank(triple_rows(), prime)


def verify(prime=1009):
    result = bridge_spans(prime), one_bridge(prime), triple_rank(prime)
    assert result == (((5, 8), (6, 15, 18)), 87, 17637), result
    return result


if __name__ == '__main__':
    print(verify())
