"""Filtering allele frequency: one-sided lower bound of the Clopper-Pearson interval.

faf95(ac, an) solves P(X >= ac | an, p) = 0.05 for p, by bisection. The tail is evaluated with
the regularized incomplete beta function, since P(X >= ac) = I_p(ac, an - ac + 1); summing the
binomial terms directly overflows once an is in the thousands, which is exactly our case.

It is the frequency the data support at 95% confidence, so a group with few samples cannot
reach a high value on a couple of observations alone.

Two cases have a closed form and are used as tests, together with a cross-check against the
direct binomial sum wherever that sum is still computable (see teste_faf()):
    ac == an  ->  alpha ** (1 / an)
    ac == 1   ->  1 - (1 - alpha) ** (1 / an)
"""
from __future__ import annotations

from math import comb, exp, lgamma, log, log1p

ALFA = 0.05
_MINIMO = 1e-300


def _betacf(a: float, b: float, x: float, itmax: int = 300, eps: float = 3e-16) -> float:
    """Continued fraction for the incomplete beta function (Lentz's method)."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < _MINIMO:
        d = _MINIMO
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < _MINIMO:
            d = _MINIMO
        if abs(c) < _MINIMO:
            c = _MINIMO
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        if abs(d) < _MINIMO:
            d = _MINIMO
        if abs(c) < _MINIMO:
            c = _MINIMO
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betai(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lpref = lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)
    pref = exp(lpref)
    if x < (a + 1.0) / (a + b + 2.0):
        return pref * _betacf(a, b, x) / a
    return 1.0 - pref * _betacf(b, a, 1.0 - x) / b


def p_maior_igual(ac: int, an: int, p: float) -> float:
    """P(X >= ac) for X ~ Binomial(an, p), via the incomplete beta identity."""
    if ac <= 0:
        return 1.0
    if ac > an:
        return 0.0
    return betai(float(ac), float(an - ac + 1), p)


def _p_maior_igual_direto(ac: int, an: int, p: float) -> float:
    """Same quantity by direct summation; only usable for small an (used by the test)."""
    if ac <= 0:
        return 1.0
    return 1.0 - sum(comb(an, k) * p ** k * (1.0 - p) ** (an - k) for k in range(ac))


def faf95(ac: int, an: int, alfa: float = ALFA) -> float:
    """Lower bound of the one-sided 95% confidence interval for ac/an."""
    if an <= 0 or ac <= 0:
        return 0.0
    if ac >= an:
        return alfa ** (1.0 / an)
    lo, hi = 0.0, ac / an
    for _ in range(100):
        meio = (lo + hi) / 2
        if p_maior_igual(ac, an, meio) < alfa:
            lo = meio
        else:
            hi = meio
    return lo


def teste_faf() -> None:
    for an in (10, 50, 200, 2000, 6404):
        esperado = ALFA ** (1.0 / an)
        assert abs(faf95(an, an) - esperado) < 1e-9, ("ac==an", an)
        esperado = 1.0 - (1.0 - ALFA) ** (1.0 / an)
        assert abs(faf95(1, an) - esperado) < 1e-9, ("ac==1", an)
    # continued fraction against direct summation, where the sum is still computable
    for an in (20, 100, 400):
        for ac in (1, 2, 5, 13):
            for p in (0.001, 0.01, 0.05, 0.3):
                a_, b_ = p_maior_igual(ac, an, p), _p_maior_igual_direto(ac, an, p)
                assert abs(a_ - b_) < 1e-10, (ac, an, p, a_, b_)
    assert faf95(0, 100) == 0.0
    assert faf95(5, 1000) < 5 / 1000 < faf95(50, 1000)
    assert faf95(10, 100) > faf95(10, 1000)
    assert faf95(400, 6404) < 400 / 6404
    print("faf: ok (casos analíticos, fração continuada x soma direta, monotonicidade)")


if __name__ == "__main__":
    teste_faf()
