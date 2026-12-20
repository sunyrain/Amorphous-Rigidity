"""Finite algebraic checks for CHEMICAL_COVARIANCE.md. Stdlib only."""
import itertools
import math
import unittest
from fractions import Fraction as F


def pi(eps, t):
    return ((eps-t)/2, 1-eps, (eps+t)/2)


def joint(eps, r, s):
    """Exact formula for P(X_r=i, X_s=j) in the three-state flow."""
    delta = s-r
    p, q, z = pi(eps, r)
    x = -q*math.expm1(-delta/(4*q))
    return (
        (p-delta/2, x, delta/2-x),
        (0.0, q-x, x),
        (0.0, 0.0, z),
    )


def transported(eps, r, s, f):
    mu = joint(eps, r, s)
    return tuple(sum(mu[i][j]*f[i] for i in range(3))/p
                 for j, p in enumerate(pi(eps, s)))


def norm(f, p, b):
    return sum(w*abs(x)**b for w, x in zip(p, f))**(1/b)


def entropy(v, p):
    m = sum(x*y for x, y in zip(v, p))
    if not m:
        return 0.0
    return sum(x*y*math.log(x/m) for x, y in zip(v, p) if x)


def weights(eps, t, xs):
    return math.prod(pi(eps, t)[x] for x in xs)


def v(x, i, y):
    return x[:i] + (y,) + x[i+1:]


class CovarianceTests(unittest.TestCase):
    def test_transport(self):
        for eps in (.001, .11, .5, .9, .999):
            for a, b in ((-.99, .99), (-.2, .7), (.1, .1001)):
                r, s = eps*a, eps*b
                m = joint(eps, r, s)
                self.assertGreaterEqual(min(map(min, m)), 0)
                for i in range(3):
                    self.assertAlmostEqual(sum(m[i]), pi(eps, r)[i])
                    self.assertAlmostEqual(sum(row[i] for row in m), pi(eps, s)[i])
                u = (r+s)/2
                f = (7, 4, 81)
                direct = transported(eps, r, s, f)
                step = transported(eps, u, s, transported(eps, r, u, f))
                for x, y in zip(direct, step):
                    self.assertAlmostEqual(x, y, places=9)

    def test_logsobolev_and_v4(self):
        for eps in (.01, .1, .3, .7, .98):
            for r, s in ((-.8*eps, .9*eps), (.1*eps, .11*eps)):
                p, q = pi(eps, r), pi(eps, s)
                a = 1/(1-.5*math.exp(-.75*(s-r)))
                for f in itertools.product((0, .04, .2, .4, 1, 2, 4), repeat=3):
                    self.assertLessEqual(entropy([x*x for x in f], p),
                                         .5*(max(f)-min(f))**2+1e-12)
                    self.assertLessEqual(norm(transported(eps, r, s, f), q, 2),
                                         norm(f, p, a)+1e-12)
                    b = a
                    w = [x**b for x in f]
                    e = sum(w[i]+(b-1)*w[j]-b*f[i]*f[j]**(b-1)
                            for i, j in itertools.combinations(range(3), 2))
                    self.assertGreaterEqual(e+1e-12, 3*(b-1)*entropy(w, p))

    def test_derivative(self):
        eps, s, t = .7, .05, .3
        b = 1.6
        z = (.3, 3., .2)
        m = sum(x**b*y for x, y in zip(z, pi(eps, s)))
        en = entropy([x**b for x in z], pi(eps, s))
        flux = sum(z[i]**b+(b-1)*z[j]**b-b*z[i]*z[j]**(b-1)
                   for i, j in itertools.combinations(range(3), 2))/4
        diff = .75*(b-1)*en-flux
        def lognorm(h):
            a = 1/(1-(1-1/b)*math.exp(.75*h))
            g = transported(eps, s, s+h, z)
            return math.log(norm(g, pi(eps, s+h), a))
        h = 1e-6
        slope = (4*lognorm(h)-3*lognorm(0)-lognorm(2*h))/(2*h)
        self.assertAlmostEqual(b*m*slope, diff, places=7)

    def test_covariance_partial_order(self):
        eps, r, s = .2, .03, .05
        m = joint(eps, r, s)
        # The backwards kernel here is not monotone.
        g = transported(eps, r, s, (0, 1, 1))
        self.assertGreater(g[1], g[2])
        for a, b in itertools.product((1, 2), repeat=2):
            hh = sum(m[i][j] for i in range(a, 3) for j in range(b, 3))
            self.assertGreater(hh, sum(pi(eps, r)[a:])*sum(pi(eps, s)[b:]))

    def test_all_two_site_events(self):
        eps, r, s = .65, -.2, .0
        a = 1/(1-.5*math.exp(-.75*(s-r)))
        xs = list(itertools.product(range(3), repeat=2))
        ups = []
        for mask in range(1, 512):
            u = {x for i, x in enumerate(xs) if mask & (1 << i)}
            if all(v(x, i, 2) in u and v(x, i, max(1, x[i])) in u
                   for x in u for i in range(2)):
                ups.append(u)
        self.assertEqual(len(ups), 19)
        for A in ups:
            pa = sum(weights(eps, r, x) for x in A)
            low = [sum(weights(eps, r, x) for x in xs
                       if v(x, i, 2) in A and v(x, i, 0) not in A) for i in range(2)]
            rest = list(set(xs)-A)
            for m in range(1 << len(rest)):
                B = {x for i, x in enumerate(rest) if m & (1 << i)}
                pb = sum(weights(eps, s, x) for x in B)
                high = [sum(weights(eps, s, x) for x in xs for y in (0, 1)
                            if v(x, i, y) in B and v(x, i, y+1) not in B)
                        for i in range(2)]
                self.assertLessEqual(pa*pb,
                                     sum(i**(1/a)*math.sqrt(d) for i, d in zip(low, high))+1e-12)

    def test_exponents(self):
        for a in (F(1), F(4, 5), F(1, 10), F(1, 100)):
            ell = 1/a
            upper = 2/(3*ell+2)
            sigma = upper*F(99, 100)
            slack = F(1, 1000)
            fixed = 2*(1-sigma)/(3*ell+slack)
            self.assertGreater(fixed, sigma)
            tau = F(0)
            for _ in range(100):
                if tau >= sigma:
                    break
                updated = 2*(1+tau-sigma)/(3*ell+2+slack)
                self.assertLess(tau, updated)
                self.assertLess(updated*ell, 2)
                self.assertEqual(2-updated, 1-tau+sigma+(3*ell+slack)*updated/2)
                tau = updated
            self.assertGreaterEqual(tau, sigma)
            self.assertEqual(1/(F(4, 3)+4/(3+4*a)), F(3, 8)*(1+upper))

    def test_ordinary_thinning_witness(self):
        # A star whose source s connects to a lamp behind the cut.
        # Indicator of finite pinning reads the first inner edge only.
        # For every high graph pick a deterministic available remote cut.
        # All p-thinnings are enumerated; a surviving high source at p
        # contributes to a false finite label after the distant cut.
        delta = F(1, 4)
        for k in range(1, 6):
            for high in itertools.product((0, 1), repeat=k+1):
                cut = sum(high[1:])
                both = F(0)
                false = F(0)
                for bits in itertools.product((0, 1), repeat=len(high)):
                    mass = (1-delta)**sum(bits)*delta**(len(bits)-sum(bits))
                    low = [a*b for a, b in zip(high, bits)]
                    if low[0]:
                        if any(low[1:]):
                            both += mass
                        else:
                            false += mass
                self.assertLessEqual(delta**cut*both, false)

    def test_sum_cuts(self):
        for counts in itertools.product(range(4), repeat=6):
            e = list(zip(itertools.combinations(range(4), 2), counts))
            charges = [sum(mass for edge, mass in e if k in edge)
                       for k in range(1, 4)]
            self.assertLessEqual(sum(charges), 2*sum(counts))
            for b in (1, 2, 3):
                large = sum(c>b for c in charges)
                self.assertLessEqual(large*b, 2*sum(counts))

    def test_iteration(self):
        gap = 4*math.log(5/3)/3
        self.assertAlmostEqual(gap, .6811008316879876)
        for d in (.001, .1, .7, 1.7):
            last = 0
            for n in (1, 2, 10, 100, 1000):
                val = (2-math.exp(-.75*d/n))**n
                self.assertGreater(val, last)
                self.assertLess(val, math.exp(.75*d))
                last = val


if __name__ == "__main__":
    unittest.main()
