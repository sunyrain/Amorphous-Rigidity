"""Exact algebra for Six directed simple shears. Run with Python 3 and SymPy."""
from itertools import product
import sympy as s

I = s.eye(3)
T = s.Rational
cyclic = [(0, 1), (1, 2), (2, 0)]
outer = lambda x: x*x.T
pair = lambda x, y: (x.T*y).trace()

def check(lhs, rhs, label):
    delta = lhs - rhs
    items = list(delta) if isinstance(delta, s.MatrixBase) else [delta]
    if any(s.simplify(t) != 0 for t in items):
        raise ArithmeticError(f"{label} failed: {delta}")

# Orthonormal basis of traceless symmetric matrices
B = [(I[:, i]*I[:, j].T + I[:, j]*I[:, i].T)/s.sqrt(2) for i, j in cyclic]
B.extend([s.diag(1, -1, 0)/s.sqrt(2), s.diag(1, 1, -2)/s.sqrt(6)])
def vec(M):
    return s.Matrix([pair(b, M) for b in B])

def tensors(a, n):
    check(s.Matrix.hstack(a, n).T*s.Matrix.hstack(a, n), s.eye(2), "orthogonal pair")
    return (a*n.T+n*a.T)/2, (outer(n)-outer(a))/2

def six():
    check(s.Matrix.hstack(*[vec(b) for b in B]), s.eye(5), "basis")
    check(sum((b*b for b in B), s.zeros(3)), 5*I/3, "sum of squares")
    c, t = s.sqrt(T(3, 5)), s.sqrt(T(2, 5))
    a0, b0 = s.sqrt((1+c)/2), s.sqrt((1-c)/2)
    check(2*a0*b0, t, "angle")
    frame, extra = s.zeros(5), s.zeros(3)
    for i, j in cyclic:
        x, y = I[:, i], I[:, j]
        D0, H0 = tensors(x, y)
        for sign in [-1, 1]:
            a, n = a0*x + sign*b0*y, -sign*b0*x+a0*y
            D, H = tensors(a, n)
            check(D, c*D0+sign*t*H0, "D rotation")
            check(H, c*H0-sign*t*D0, "H rotation")
            frame += outer(vec(c*D0+sign*t*H0))/6
            extra += (c*H0-sign*t*D0)/6
    check(frame, s.eye(5)/10, "six second moments")
    check(extra, s.zeros(3), "six stress balance")
    print("Six shears: 15 second moments and 5 stress components exact.")

def five():
    h = s.sqrt(T(2,45))
    p, q = T(1,3)+h, T(1,3)-h
    a = s.Matrix([s.sqrt(1-p), 0, s.sqrt(p)])
    n = s.Matrix([-s.sqrt(p*q), s.sqrt(1-p-q), s.sqrt(q*(1-p))])/s.sqrt(1-p)
    D, H = tensors(a, n)
    # Squared norms in the three weight spaces of axial rotations
    r = T(3,2)*D[2,2]**2
    t = 2*(D[0,2]**2+D[1,2]**2)
    check(s.Matrix([r, t, pair(D,D)-r-t]), s.Matrix([1,2,2])/10, "axial powers")
    z = s.Symbol("z")
    cycl = s.cyclotomic_poly(5,z)
    for k in range(1,5):
        check(s.rem(sum(z**(j*k) for j in range(5)),cycl,z), 0, "azimuthal cancellation")
    Hbar = s.diag(-H[2,2]/2,-H[2,2]/2,H[2,2])
    check(Hbar,h*s.diag(1,1,-2)/2, "five stress term")
    print("Five shears with one stress scalar: weight spaces, harmonics and correction exact.")

def obstruction():
    # Off the diagonal the orthogonality of E_i,E_j imposes uv=-xy.
    x,y,u,v = s.symbols("x y u v")
    check(x*y-u*v-50*(-3*x/5)*(-3*y/5)/9, -(x*y+u*v), "off diagonal")
    check(T(1,9)+T(50,9)*T(2,5)**2,1,"diagonal")
    print("Five-shear obstruction: Gram identity coefficients exact. Rank proof in note.")

def span():
    # Rational rotations via unit-normalized quaternion products.
    # Coordinates need not be orthonormal here since only ranks are used.
    rows = []
    for x, y, z in product(range(-2,3),repeat=3):
        v = s.Matrix([x,y,z])
        A = s.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
        R = I + 2*(A+A*A)/(1+v.dot(v))
        D,H = tensors(R[:,0],R[:,1])
        f = lambda M: [M[0,0],M[1,1],M[0,1],M[0,2],M[1,2]]
        d = f(D)
        rows.append([d[i]*d[j] for i in range(5) for j in range(i,5)]+f(H))
    M = s.Matrix(rows)
    check(M[:,:15].to_DM().rank(),15,"quadratic rank")
    check(M.to_DM().rank(),20,"full rank")
    print("Rational directions: ranks 15 and 20 for the quadratic and full spaces.")

if __name__ == "__main__":
    six()
    five()
    obstruction()
    span()
