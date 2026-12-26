#!/usr/bin/env python3
"""Exact ancillary calculations for the three-dimensional shrinker argument.
Python 3.8+, standard library, one process. No files or network required.
This verifies finite identities only. See the README for the mathematical scope.
"""

import os

for var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[var] = "1"

import math
from fractions import Fraction as Q
from itertools import permutations

count = 0


class Poly:
    """Sparse multivariate polynomials over Q. Keys are sorted tuples."""

    def __init__(self, x):
        if isinstance(x, dict):
            self.terms = {k: v for k, v in x.items() if v}
        elif isinstance(x, str):
            self.terms = {(x,): Q(1)}
        else:
            self.terms = {(): Q(x)} if x else {}

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __add__(self, other):
        a = self.terms.copy()
        for k, v in poly(other).terms.items():
            a[k] = a.get(k, 0) + v
        return Poly(a)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-poly(other))

    def __rsub__(self, other):
        return poly(other) + (-self)

    def __mul__(self, other):
        a = {}
        for k, v in self.terms.items():
            for j, w in poly(other).terms.items():
                key = tuple(sorted(k + j))
                a[key] = a.get(key, 0) + v * w
        return Poly(a)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self * Q(1, n)

    def diff(self, x):
        a = {}
        for m, c in self.terms.items():
            if x in m:
                i = m.index(x)
                a[m[:i] + m[i + 1 :]] = c * m.count(x)
        return Poly(a)


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


def vars_(names):
    return tuple(Poly(k) for k in names.split())


def check(flag, name):
    global count
    if not flag:
        raise AssertionError(name)
    count += 1


def ident(left, right, name):
    remainder = poly(left) - right
    check(not remainder.terms, (name, remainder.terms))


def determinant(matrix):
    n = len(matrix)
    ans = Poly(0)
    for perm in permutations(range(n)):
        inv = sum(perm[i] > perm[j] for i in range(n) for j in range(i + 1, n))
        prod = Poly((-1) ** inv)
        for i, j in enumerate(perm):
            prod *= matrix[i][j]
        ans += prod
    return ans


def radial():
    x, p, d, B, z, tau = vars_("x p d B z tau")
    H, L = 2 + x, 2 + x + d
    Dp = (1 - L + 2 * z) * p - (L - 2) * H
    Dd = -d + 2 * tau * z * (L - 2 - B)
    # U=(H+p)/r^2. Multiply the integrated density flux by r.
    ident(p + Dp - 2 * (H + p) + L * (H + p), 2 * z * p, "mass flux")
    ident((H + p) - (L + p + Dd), 2 * tau * z * (2 + B - L), "signal source")
    ident(Dp, 2 * z * p - (1 + x + d) * p - (x + d) * (2 + x), "outer p")
    ident(Dd, (2 * tau * z - 1) * d + 2 * tau * z * (x - B), "outer d")
    half = Q(1, 2)
    C = [[0, half, 0, 0], [-1, -half, -1, 0], [0, 0, -half, 0], [0, 0, 0, 0]]
    A = [[0, 0, 0, 0], [0, 1, 0, 0], [tau, 0, tau, -tau], [0, 0, 0, 0]]
    # Check each entry of the Jacobian of z d/dz by coefficient extraction.
    for i, row in enumerate([p / 2, Dp / 2, Dd / 2, Poly(0)]):
        for j, letter in enumerate(("x", "p", "d", "B")):
            coeff = Poly(
                {
                    tuple(y for y in m if y not in ("x", "p", "d", "B")): c
                    for m, c in row.terms.items()
                    if tuple(y for y in m if y in ("x", "p", "d", "B")) == (letter,)
                }
            )
            ident(coeff, A[i][j] * z + C[i][j], "linearization")
    ident(
        sum(
            A[0][j] * u + A[2][j] * u - A[3][j] * u for j, u in enumerate((x, p, d, B))
        ),
        tau * (x + d - B),
        "diagonalization",
    )
    (t,) = vars_("t")
    M = [[2 * C[i][j] for j in range(3)] for i in range(3)]
    mat = [[t * (int(i == j)) - M[i][j] for j in range(3)] for i in range(3)]
    ident(determinant(mat), (t + 1) * (t * t + t + 2), "indicial polynomial")
    ident((2 * t + 1) * (2 * t + 1) + 7, 4 * (t * t + t + 2), "oscillation frequency")
    a, j, c, e = vars_("a j c e")
    # Rows below specify z times derivatives after factoring out sqrt(z).
    adj = [
        -a / 2 + j - tau * z * c,
        -a / 2 - z * j,
        j - tau * z * c,
        tau * z * c - e / 2,
    ]
    for k, u in enumerate((a, j, c, e)):
        ident(
            adj[k]
            + u / 2
            + sum(v * (A[i][k] * z + C[i][k]) for i, v in enumerate((a, j, c, e))),
            0,
            "adjoint",
        )
    ident(adj[2] - adj[0], a / 2, "weighted average")
    ident(adj[1] + adj[2] - adj[0], -z * j, "first return")
    ca, cj, cc, ce = -tau / 2, tau / 4, -3 * tau / 4, 2 * tau / 3
    ident(ca, -ca / 2 + cj - tau, "a coefficient")
    ident(cj, -ca / 2, "j coefficient")
    ident(cc, cj - tau, "c coefficient")
    ident(ce, tau - ce / 2, "e coefficient")
    (r,) = vars_("r")
    denom = 2 + r

    # r here denotes radius squared. D acts as 2r d/dr.
    def log_derivative(num, n):
        return 2 * r * (denom * num.diff("r") - n * num)

    num = 4 * r
    pnum = log_derivative(num, 1)
    dpnum = log_derivative(pnum, 2)
    ident(num * denom + pnum, 4 * r * (6 + r), "fundamental density")
    ident(
        dpnum,
        ((1 + r / 2) * denom - num) * pnum - (num - 2 * denom) * num * denom,
        "fundamental profile",
    )
    # Coefficient of r^{-2} in H=A+H1/r^2, L=2b+O(r^{-2}).
    A0, b = vars_("A0 b")
    h1 = 2 * (1 - b) * A0
    # Dp has zero constant term. The two forcing terms in (5) must cancel.
    ident(-h1 - (2 * b - 2) * A0, 0, "H balance")
    ident(A0 + (4 * b - 2 * A0) / 2, 2 * b, "signal tail from the Gaussian flux")


def matching_and_trace():
    """Finite coefficient checks for the adjoint slope, core phase and angular test."""
    a, j, c, e, tau, z = vars_("a j c e tau z")
    # D = z*d/dz. For each primitive sqrt(z)*f, factor out sqrt(z).
    Da = -a / 2 + j - tau * z * c
    Dc = j - tau * z * c
    De = tau * z * c - e / 2
    F = c - a
    ident(Dc - Da + F / 2, c / 2, "first primitive")
    ident(Da + De + (a + e) / 2, j, "difference of primitives")
    ident(Dc + De + (c + e) / 2, j + c / 2, "second primitive")
    # For a mode mu^(-lambda), with theta=-omega log(mu),
    # the real amplitude exponent disappears on dividing by sqrt(mu).
    (freq,) = vars_("iomega")
    lam = freq - Q(1, 2)
    ident(-lam - Q(1, 2), -freq, "normalized scale derivative")
    # Central density is mu^(-2). A pi phase increment costs pi/omega
    # in -log(mu), so the dimensionless coefficient is 2/(omega/sqrt(7)).
    omega_sq = Q(4 * 2 - 1, 4)
    check(4 * 7 / omega_sq == 4 ** 2, "squared half-turn coefficient")
    ell, m, root, x, y = vars_("ell m root x y")
    ident(ell * (x + y) + m * root * y, ell * x + (ell + root * m) * y,
          "rescaled matching columns")
    # The angular equation has a sphere Laplacian term L and a unit-sphere
    # field term G. I = integral of L + r G; F=r^2*q, B=average(phi U V_r).
    r, q, B, M, I, L, G = vars_("r q B M I L G")
    H = M + 2 * I
    twice_r2_qprime = r * r * r * q + 2 * r * r * B - H
    ident(twice_r2_qprime - 2 * r * r * B + 2 * I,
          r * r * r * q - M, "tested ball flux")
    Fp = 2 * r * q + twice_r2_qprime / 2
    ident(Fp - (r * r * q) * r / 2 - 2 * r * q,
          r * r * B - H / 2, "tested integrating factor")
    Hp = r * r * q + 2 * (L + r * G)
    ident(r * Hp - H, r * r * r * q - H + 2 * r * L + 2 * r * r * G,
          "angular primitive quotient")
    for order in range(3):
        ident(-2 - order + Q(3, 2), -Q(1, 2) - order, "shell Sobolev scaling")
    ident(1 - Q(3, 4), Q(1, 4), "fast trace scaling")
    # dh/dsigma=-h for h=kappa*lambda*s, with ds/dsigma=-s.
    k, loss, s = vars_("k loss s")
    ident(-s * (k * loss * s).diff("s"), -k * loss * s, "degradation exponent")


def spherical_mean():
    # Recover the spherical ODE by integrating the divergence and drift.
    r, M, u, B = vars_("r M u B")
    # 2r^2 * u' = 2r^2 B u + r^3 u - M. Here B is the signed mean drift.
    du = 2 * r * r * B * u + r * r * r * u - M
    ident(du - 2 * r * r * B * u - 2 * M - (r * r * r * u - 3 * M), 0, "spherical flux")
    # Moments of (r/2) exp(-r*h/2) dh, with q=1/r.
    q, C = vars_("q C")

    def moment(n):
        a = Poly(math.factorial(n))
        for _ in range(n):
            a *= 2 * q
        return a

    ident(
        1 - (2 * q + C) * moment(1) - moment(2) / 4,
        1 - 2 * C * q - 6 * q * q,
        "spherical lower error",
    )
    # r>=16(C+1): 1/(1-2C/r)<=8/7. Bound the normalized upper
    # kernel at a maximum of M(t)/t^4 by integrating its three terms.
    q0 = Q(1, 16)
    A = Q(8, 7)
    terms = [
        Q(math.factorial(n)) * coeff * (2 * q0 * q0) ** n * A ** (n + 1)
        for n, coeff in enumerate([1, 2, 1])
    ]
    check(sum(terms) < 2, "cannot reach a maximum in the interior")
    check(1 - Q(1, 8) - 6 * q0 * q0 > Q(4, 5), "positive tail lower bound")


def paired_series():
    # Formal power series, tau is a polynomial variable. The two recurrences
    # follow from (13) and the adjoint with the sqrt(z) removed.
    (tau,) = vars_("tau")
    primal = [(Poly(0), Poly(0), Poly(0), Poly(1))]
    dual = [(Poly(0), Poly(0), Poly(1), Poly(0))]
    for n in range(1, 19):
        x0, p0, d0, B0 = primal[-1]
        d = 2 * tau * (x0 + d0 - B0) / (2 * n + 1)
        x = (p0 - d) / (2 * n * n + n + 1)
        p = 2 * n * x
        primal.append((x, p, d, Poly(0)))
        _, j0, c0, _ = dual[-1]
        a = (-2 * j0 - 2 * n * tau * c0) / (2 * n * n + n + 1)
        j = (-a / 2 - j0) / n
        c = (j - tau * c0) / n
        e = 2 * tau * c0 / (2 * n + 1)
        dual.append((a, j, c, e))
        ident(n * p, p0 - x - p / 2 - d, "regular density recurrence")
        ident(n * d, tau * (x0 + d0 - B0) - d / 2, "regular signal recurrence")
        ident(n * a, -a / 2 + j - tau * c0, "dual recurrence")
        ident(a, c - c / (2 * n + 1), "average coefficient")
        ident(
            sum(primal[i][k] * dual[n - i][k] for i in range(n + 1) for k in range(4)),
            0,
            "pairing",
        )
    ident(primal[1][0], tau / 6, "regular x_1")
    ident(dual[1][0], -tau / 2, "adjoint a_1")
    ident(dual[1][2], -3 * tau / 4, "adjoint c_1")


def dynamics():
    k, Lu, Lw, F, s, t = vars_("k Lu Lw F s t")
    # Z=w-a*u. The drift is identical in both source equations.
    ident(
        (k - 1) * k * (Lw - Lu) - k * (Lu + F),
        k * ((k - 1) * Lw - k * Lu) - k * F,
        "heat shear",
    )
    # Lower-left entry of the triangular heat kernel. Use independent
    # heat multipliers in consecutive times, cancelling k-1 first.
    S, T, R, V = vars_("S T R V")
    ident(
        k * (S - T) * R + T * k * (R - V), k * (S * R - T * V), "triangular semigroup"
    )
    ident(
        k * (-S + k * T), -k * k * (S - T) + k * (k - 1) * S, "heat equation multiplier"
    )
    ident((s + t) * S * R, s * S * R + S * t * R, "equal speed limit")
    # Test of the symmetry exponents against the scaling generator.
    # [D0, Delta]=-Delta and [D0,partial]=-partial/2.
    # Delta P+B=P+(y.grad P)/2, so differentiating in translations and scale:
    A, B, C = vars_("A B C")
    ident(A + B - (A + B - C / 2), C / 2, "translation exponent")
    ident(4 * (A + B) + C - (2 * (A + B) + C), 2 * (A + B), "scale exponent")
    half = Q(1, 2)
    ident(-1 + 3 * half * half, -Q(1, 4), "free dilation exponent")
    ident(-(3 - 2) * half * half, -Q(1, 4), "field multiplier")
    ident(1 - half - Q(1, 4), Q(1, 4), "short time beta integral")
    ident(half + 3 * half * (Q(2, 3) - half), Q(3, 4), "heat L3/2 to L2")
    ident(1 - Q(3, 4) - half, -Q(1, 4), "Kato convolution")
    ident((1 + Q(3, 4) + Q(1, 8)) * half, Q(15, 16), "Sobolev gain")
    ident(16 * Q(1, 8), 2, "restart count")
    ident(2 * Q(3, 2) - 3, 0, "critical strong norm")
    ident(2 - 3 + 1, 0, "critical ball norm")
    # Factorization of the cutoff drift for M(t,r) and a stationary core.
    M, N, q, chi, dchi, r2 = vars_("M N q chi dchi r2")
    ident(
        r2 * dchi * q - chi * N * q + M * chi * q,
        r2 * dchi * q + chi * q * (M - N),
        "cutoff flux",
    )
    # PE differentiation in the radial variable
    u, m, ir = vars_("u M inv_r")
    ident(
        -2 * ir * ir + u - 2 * m * ir * ir * ir + 2 * u,
        -2 * ir * ir + 3 * u - 2 * m * ir * ir * ir,
        "radial derivative coefficient",
    )


def trace_and_signal():
    """Radial powers near zero in Section 7.3 and the Gaussian weight in Section 11."""
    dimension = 3

    # The distribution function for |x|^(-alpha) scales as level^(-3/alpha).
    check(Q(dimension, 2) == Q(3, 2), "weak endpoint for inverse square")

    # Local square integrability of the j-th radial derivative at zero
    # requires the exponent of r in the radial integral to exceed -1.
    def radial_power(alpha, j):
        return dimension - 1 - 2 * (alpha + j)

    check(radial_power(2, 0) <= -1, "inverse square fails local L2")
    check(radial_power(1, 0) > -1, "inverse radius is locally L2")
    check(radial_power(1, 1) <= -1, "inverse radius fails local H1")

    # For g_lambda(x) = lambda^2 g(lambda x), heat time scales by lambda^2.
    # The L2 factor is lambda^(2-3/2), and the time weight cancels it.
    ident(2 - Q(dimension, 2) - 2 * Q(1, 4), 0, "heat norm scaling")

    # I = -r^2 Vbar'.  With Wbar = Ubar - tau*b + tau*I/(2r),
    # differentiate I exp(-tau*r^2/4), then remove the Gaussian.
    r, tau, b, mean_u, flux = vars_("r tau b mean_u flux")
    flux_prime = r * r * (mean_u - tau * b) + tau * r * flux / 2
    weighted_derivative = flux_prime - tau * r * flux / 2
    ident(weighted_derivative, r * r * (mean_u - tau * b), "weighted signal flux")
    # At zero density the integrated identity has only the b term.
    ident(weighted_derivative - r * r * mean_u, -tau * b * r * r, "zero-density term")
    # The 1/r correction in I comes from integrating a constant
    # correction (2*b - A) against the Gaussian tail 2/(tau*r).
    (amplitude,) = vars_("amplitude")
    ident(2 * (2 * b - amplitude), 4 * b - 2 * amplitude, "subleading flux coefficient")


if __name__ == "__main__":
    radial()
    paired_series()
    matching_and_trace()
    spherical_mean()
    dynamics()
    trace_and_signal()
    print("PASS", count, "exact checks (polynomials and rational exponents).")
    print("Analytic estimates and PDE theorems are not machine-checked.")
