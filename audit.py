"""Independent diagnostics for the harmonic calculation and chord representation."""

from fractions import Fraction as Q

import mpmath as mp
from check import enclose, require


def direct_mode(l, p):
    # Integrate over the inward cosine, avoiding a square-root singularity
    # after integration over the great-circle frame.
    # cos^l along a great circle decomposes by the elementary double/triple angles.
    if l == 2:
        modes = [(0, mp.mpf(1) / 4), (2, mp.mpf(3) / 4)]
        f, q = mp.mpf(9) / 8, -mp.mpf(1) / 5
    elif l == 3:
        modes = [(1, mp.mpf(3) / 8), (3, mp.mpf(5) / 8)]
        f, q = mp.mpf(15) / 4, -mp.mpf(2) / 7
    else:
        raise ValueError(l)
    x = mp.mpf(p.numerator) / p.denominator

    def term(c, m, j):
        if not c:
            return mp.mpf(0)
        t = m * 2 * mp.asin(c)
        wave = mp.exp(mp.j * t)
        response = wave / (1 - x * wave)
        delta = mp.j * (mp.mpf(3) / 2 * mp.sin(t) / c - 3 * m * mp.sqrt(1 - c * c))
        return (
            2
            * c
            * [
                abs(delta) ** 2 * (1 + 2 * x * response.real),
                x * (delta * response).real,
                response.real,
            ][j]
        )

    C, A, B = [
        sum(
            prob * mp.quad(lambda c, m=m, j=j: term(c, m, j), [0, 0.5, 1])
            for m, prob in modes
        )
        for j in range(3)
    ]
    return f - x * C / (1 - x * x) + 2 * (q + A) ** 2 / ((1 + x) * (1 - (1 - x) * B))


def harmonic_diagnostics():
    mp.mp.dps = 45
    for l, p in [
        (2, Q(1, 8)),
        (2, Q(169360100743, 10**12)),
        (2, Q(169360100744, 10**12)),
        (2, Q(1, 4)),
        (3, Q(17, 100)),
    ]:
        value = direct_mode(l, p)
        lo, hi = enclose(l, p, 42)
        require(
            mp.mpf(lo.numerator) / lo.denominator
            <= value
            <= mp.mpf(hi.numerator) / hi.denominator
        )
        print("Full geometric sum under integral", l, p, mp.nstr(value, 22))


def finite_chain():
    # Twelve directed edges of a tetrahedron with equal tangent weights at each
    # vertex. This is an algebraic test of the compression, not a cavity model.
    mp.mp.dps = 60
    edges = [(i, j) for i in range(4) for j in range(4) if i != j]
    U, R, P = [mp.matrix(12) for _ in range(3)]
    F = mp.matrix(12, 1)
    for idx, (i, j) in enumerate(edges):
        others = [k for k in range(4) if k != i]
        image = others[(-others.index(j)) % 3]
        U[idx, edges.index((j, i))] = 1
        R[idx, edges.index((i, image))] = 1
        for k in others:
            P[idx, edges.index((i, k))] = mp.mpf(1) / 3
        F[idx] = (1 + i) * (1 + j)
    F = F - mp.ones(12, 1) * sum(F) / 12
    I = mp.eye(12)
    J = mp.ones(12) / 12
    Pi = (I + U) / 2
    O = (I - R) / 2
    prev = mp.inf
    for p in map(mp.mpf, ["0", "0.125", "0.25", "0.75"]):
        T = U * (p * R + (1 - p) * P)
        # Sum covariances directly.
        g = F.copy()
        var = mp.fdot(F, F) / 12
        for _ in range(1600):
            g = T * g
            var += mp.fdot(F, g) / 6
        alpha = (1 - p) / (1 + p)
        M = Pi * (I - P + 4 * p / (1 - p) ** 2 * O) * Pi + (I - Pi) + J
        value = mp.fdot(F, mp.lu_solve(M, F)) / 12
        require(abs(alpha * var - value) < mp.mpf("1e-42") and value < prev)
        prev = value
        print("Finite chain, normalized covariance sum", mp.nstr(p), mp.nstr(value, 16))


if __name__ == "__main__":
    harmonic_diagnostics()
    finite_chain()
