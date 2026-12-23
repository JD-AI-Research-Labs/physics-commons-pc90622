"""Exact supplementary checks for the nonthermal HMF proof, Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import factorial


B2 = 2000


def fourier_coeffs(n):
    """Polynomial multiplying exp(-u) in the Fourier transform
    of (1+y^2)^(-n)/pi, u >= 0. Differentiate in the width.
    """
    poly = [F(1)]
    for j in range(1, n):
        q = [F(0)] * (j+1)
        for k, a in enumerate(poly):
            q[k] += a*(2*j-1-k)/(2*j)
            q[k+1] += a/(2*j)
        poly = q
    return poly


P3, P4, P5 = map(fourier_coeffs, [3, 4, 5])
# In the variable y=p/b, h'(p)=(1-y^2)/(b^2*(1+y^2)^2).
c = F(4, 3*B2)*(2*P5[0]-P4[0])
kappa = 3/(1-c)


# Complex numbers as pairs of rational coordinates.
def total(terms):
    x = y = F(0)
    for a, b in terms:
        x += a
        y += b
    return x, y


def scale(a, z):
    return a*z[0], a*z[1]


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def conj(z):
    return z[0], -z[1]


def transform(poly, y):
    """One-sided transform of exp(-u) times a polynomial, at y."""
    inv = scale(1/(1+y*y), (1, -y))
    power = inv
    terms = []
    for j, a in enumerate(poly):
        terms.append(scale(a*factorial(j), power))
        power = mul(power, inv)
    return total(terms)


def kernels():
    assert c == F(1, 6400)
    assert F(8, 3)*P3[0] == 1
    assert 4*kappa < B2/4
    # In u=bt, integrate K_1, b K_f and b K_h against dt=du/b.
    # The latter two kernels use g', hence y and y^2 times (1+y^2)^(-5).
    one = [F(0)] + [F(4, 3*B2)*a for a in P3]
    dp = [j*P5[j] for j in range(1, len(P5))] + [F(0)]
    f = [F(8, B2)*(a-b) for a, b in zip(P5, dp)]
    h = [F(8, B2)*(a-b) for a, b in zip(P5, P4+[F(0)])]
    weight = sum(a*factorial(j)*2**(j+1) for j, a in enumerate(one))
    assert min(one) >= 0 and weight < 1  # weight exp(bt/2)
    assert transform(one, F(0)) == (F(5, 2*B2), 0)
    for j in range(-40, 41):
        y = F(j, 7)
        k = transform(one, y)
        target = k[0]-c, k[1]
        assert transform(f, y) == scale(1/(1+y*y), target)
        assert mul((0, 1), transform(h, y)) == scale(y/(1+y*y), target)
    print("c =", c, " K_1 mass =", transform(one, F(0))[0],
          " weighted mass =", weight)
    print("First-harmonic transform identities for f,h at 81 momenta passed.")


def particle_check(n, shift):
    """Compare b D(log w) directly with b delta R from (3).
    Use z=exp(i theta) and y=p/b to remove all square roots.
    """
    y = [F(3*j*j-7*j+shift, n+1) for j in range(n)]
    params = [F(2*j-shift, 3+j) for j in range(n)]
    z = [scale(1/(1+t*t), (1-t*t, 2*t)) for t in params]
    M = total(z)
    # Compute the force directly as a pair sum.
    acc = [sum(mul(w, conj(v))[1] for w in z)/n for v in z]
    lhs = sum(-6*q*a/(1+q*q) for q, a in zip(y, acc))
    rhs = F(0)
    for sign, mean in [(1, 0), (-1, 2*B2*c)]:
        # g and dg here are b*phi(by) and its y derivative.
        if sign == 1:
            g = [1/(1+q*q) for q in y]
            dg = [-2*q/(1+q*q)**2 for q in y]
        else:
            g = [q/(1+q*q) for q in y]
            dg = [(1-q*q)/(1+q*q)**2 for q in y]
        G = total(scale(a, v) for a, v in zip(g, z))
        DG = total(mul(v, (d*a/B2, q*f))
                   for v, q, f, d, a in zip(z, y, g, dg, acc))
        lhs += 2*kappa*sign*mul(conj(G), DG)[0]/n
        D0 = sum(dg)-n*mean
        D2 = total(scale(d, mul(v, v)) for d, v in zip(dg, z))
        bracket = total([scale(D0, M), scale(-1, mul(conj(M), D2))])
        rhs += kappa*sign*mul(conj(G), bracket)[1]/(B2*n*n)
    assert lhs == rhs
    return rhs != 0


def matchings(rows):
    if not rows:
        yield ()
        return
    a = rows[0]
    for j, b in enumerate(rows[1:], 1):
        if a[0]+b[0] == 0:
            for tail in matchings(rows[1:j]+rows[j+1:]):
                yield ((a, b),)+tail


def pairings():
    """Enumerate time phases of every angularly permitted pairing (7).
    Each row lists angular frequency, coefficient of t, coefficient of s.
    """
    cubic = [tuple(sign*k for k in ks)
             for ks in [(-1, 1, 0), (-1, -1, 2)] for sign in (-1, 1)]
    triples = [tuple((k, k) for k in ks) for ks in cubic]
    quartics = []
    for ks in cubic:
        for j, k in enumerate(ks):
            if k:
                for sig in (-1, 1):
                    rest = tuple((h, h) for i, h in enumerate(ks) if i != j)
                    quartics.append(((k-sig, k), (sig, 0))+rest)
    for patterns in (triples, quartics):
        full = flat = 0
        for p, q in product(patterns, repeat=2):
            rows = [(k, a, 0) for k, a in p]+[(k, 0, a) for k, a in q]
            for pairs in matchings(rows):
                full += 1
                if all(a[1]+b[1] == 0 for a, b in pairs):
                    flat += 1
                    # Only the internal first-harmonic contractions survive.
                    assert len(p) == 3 and p[2] == q[2] == (0, 0)
                    assert all(a[2]+b[2] == 0 for a, b in pairs)
        assert full and flat == (4 if patterns is triples else 0)
        print("Degree", 2*len(patterns[0]), "allowed pairings:", full,
              "without t decay:", flat)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    kernels()
    count = sum(particle_check(n, j) for n in range(1, 14) for j in range(-2, 4))
    assert count > 60
    print("Exact flow identity on 78 configurations passed,", count,
          "with nonzero residual.")
    pairings()
    exponents = [-F(1, 2)-F(1, 8), -1, -1+F(3, 8),
                 -1+F(2, 4)-F(1, 2), -1+F(1, 4)]
    assert max(exponents) == -F(5, 8)
    print("Largest power in the Liouville error:", max(exponents))


if __name__ == "__main__":
    main()
