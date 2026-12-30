"""Exact mode tests and rational geometric tails. No numerical quadrature."""

from fractions import Fraction as Q
from functools import cache
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("mode certificate failed")


def harmonic(l):
    return sum(Q(1, j) for j in range(1, l + 1))


def marginal(l):
    return Q(9, 16) * (l * (l + 1) + 2 - 4 * harmonic(l))


@cache
def modes(l):
    return tuple(
        (2 * i - l, Q(comb(2 * i, i) * comb(2 * l - 2 * i, l - i), 4**l))
        for i in range((l + 1) // 2, l + 1)
    )


@cache
def frequencies(l):
    return tuple((m, v * (2 if m else 1)) for m, v in modes(l))


@cache
def cosine(k):
    return Q(0) if k % 2 else Q(1, 1 - k * k)


@cache
def halfsine(k):
    # frequency k + 1/2, k is an integer of either sign
    return Q(2 if k % 2 == 0 else -2, 4 - (2 * k + 1) ** 2)


@cache
def hh(m, j):
    z = m * j
    total = Q(0)
    for i in range(m):
        for t in range(m):
            total += (
                (1 - (i == 0) * m)
                * (1 - (t == 0) * m)
                * sum(cosine(z + a) for a in (i - t, t - i, i + t + 1, -i - t - 1))
            )
    return Q(9, 4) * total


def C(l, j):
    return sum(q * hh(m, j) for m, q in frequencies(l))


def A(l, j):
    return -Q(3, 2) * sum(
        q
        * sum(
            (1 - (i == 0) * m) * (halfsine(j * m + i) + halfsine(j * m - i - 1))
            for i in range(m)
        )
        for m, q in frequencies(l)
    )


def B(l, j):
    return sum(q * cosine(m * (j + 1)) for m, q in frequencies(l))


def enclose(l, p, N=24):
    q = Q(3, 4) * (Q(2, 2 * l + 1) - Q(2, 3))
    c = C(l, 0)
    # Half-width of each series before multiplication by its prefactor.
    tail = p ** (N + 1) / (1 - p)
    M = c + 2 * sum(p**j * C(l, j) for j in range(1, N + 1))
    m_err = 2 * c * tail
    H = q + sum(p**j * A(l, j) for j in range(1, N + 1))
    h_err = (c + 1) * tail / 2
    G = sum(p**j * B(l, j) for j in range(N + 1))
    w = 1 - (1 - p) * G
    w_err = (1 - p) * tail
    require(w > w_err)
    base = marginal(l) - p * M / (1 - p * p)
    radius = p * m_err / (1 - p * p)
    lo = base - radius + 2 * max(Q(0), abs(H) - h_err) ** 2 / ((1 + p) * (w + w_err))
    hi = base + radius + 2 * (abs(H) + h_err) ** 2 / ((1 + p) * (w - w_err))
    return lo, hi


def show(l, p, N=24):
    lo, hi = enclose(l, p, N)
    scale = 10**18
    print(
        "Mode",
        l,
        "p",
        str(p),
        "outward bounds times 10^18",
        int(lo * scale // 1),
        int(-((-hi * scale) // 1)),
    )
    return lo, hi


def run():
    require(all(sum(q for m, q in frequencies(l)) == 1 for l in range(1, 50)))
    require(C(2, 0) == 9 and C(2, 1) == -Q(27, 5) and A(2, 1) == -Q(16, 35))
    require(C(3, 0) == 24 and C(3, 1) == -Q(40, 7))
    lower = Q(169360100743, 10**12)
    upper = Q(169360100744, 10**12)
    require(show(2, lower)[0] > 0 and show(2, upper)[1] < 0)
    p = Q(17, 100)
    require(show(2, p)[1] < 0 and show(3, p)[0] > Q(1, 4))
    require(show(2, Q(1, 4), 32)[1] < -Q(2, 5))
    margins = []
    for l in range(4, 50):
        c = C(l, 0)
        bound = c * (1 + 2 * p * p / (1 - p)) + 2 * p * C(l, 1)
        margins.append(marginal(l) - p * bound / (1 - p * p))
    require(min(margins) > Q(1, 10))
    print(
        "Modes 4 to 49, lower margin exceeds 1/10, minimum at",
        4 + margins.index(min(margins)),
    )
    t = 2 * p / (1 - p) ** 2

    def coarse(l):
        return (Q(1, 2) - t) * l * (l + 1) + 1 + 4 * t - (2 + 4 * t) * harmonic(l)

    require(coarse(50) > 1 and coarse(51) > coarse(50))
    print("Tail at mode 50 and increasing difference passed")
    print("All mode checks passed")


if __name__ == "__main__":
    run()
