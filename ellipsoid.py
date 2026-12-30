"""Appendix. Exact rational arithmetic on polynomials in z and r."""

from math import comb

from flint import fmpq as Q
from flint import fmpq_mat, fmpq_mpoly_ctx

z, r = fmpq_mpoly_ctx.get(("z", "r")).gens()


def moment(n):
    """Uniform sphere mean of ((7z/8)(u_1^2+r u_2^2))^n."""
    return (
        (z * Q(7, 8)) ** n
        * sum(comb(2 * i, i) * comb(2 * (n - i), n - i) * r**i for i in range(n + 1))
        / ((2 * n + 1) * comb(2 * n, n))
    )


def tests(n=20):
    m = 1 - moment(1)
    D = moment(2) - moment(1) ** 2
    a = [Q(comb(2 * i, i), 4**i) * moment(i) for i in range(n + 2)]
    J = sum(a[: n + 1])
    S = 1 - sum(a[i] / (2 * i - 1) for i in range(1, n + 1))
    L = S - 8 * a[-1] / (2 * n + 1)
    T = (
        1
        - 3 * moment(1) / 2
        + sum(3 * a[i] / ((2 * i - 1) * (2 * i - 3)) for i in range(2, n + 1))
    )
    C = Q(1032, 49)
    R = (
        C * L**5 * J
        + (49 - C) * L**4
        + Q(283, 5) * T * L
        - Q(528, 5) * m * S**2
        - Q(96, 5) * D
    )
    H = R / z**2
    if H * z**2 != R:
        raise ArithmeticError("bad cancellation")
    return [
        ("S lower polynomial", L, Q(3, 5)),
        ("Outer edge", (L * J - Q(1384, 1323)).subs({"z": 1}), Q(1, 100)),
        ("Interior polynomial", H, Q(3, 50)),
    ]


def transform(n):
    return fmpq_mat(
        [[Q(comb(i, k), comb(n, k)) for k in range(n + 1)] for i in range(n + 1)]
    )


def certify(name, poly, target):
    d, e = map(int, poly.degrees())
    power = fmpq_mat(d + 1, e + 1)
    for index, v in poly.terms():
        power[index] = v
    bernstein = transform(d) * power * transform(e).transpose()
    if not min(bernstein.entries()) > target:
        raise ArithmeticError(name)
    print(name, "degrees", d, e, "all", (d + 1) * (e + 1), "coefficients above", target)


if __name__ == "__main__":
    for row in tests():
        certify(*row)
