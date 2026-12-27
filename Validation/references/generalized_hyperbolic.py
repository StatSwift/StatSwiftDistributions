"""廣義雙曲分配的參考值。

密度用第二類修正貝索函數的公式，尾機率直接對密度積分，和 Swift 的常態混合積分不同。
需要 mpmath。
"""
import math

from mpmath import besselk, exp, gamma, inf, log, mp, mpf, nstr, pi, quad, sqrt

mp.dps = 25


def density(l, a, b, d, m):
    g2 = a * a - b * b
    if d == 0:
        c = (g2 / 2) ** l / gamma(l) * 2 / sqrt(2 * pi)
    else:
        g = sqrt(g2)
        c = (g / d) ** l / (sqrt(2 * pi) * besselk(l, d * g))

    def f(x):
        y = x - m
        q = sqrt(d * d + y * y)
        return c * (q / a) ** (l - mpf(1) / 2) * besselk(l - mpf(1) / 2, a * q) * exp(b * y)

    return f


def report(l, a, b, d, m, x):
    l, a, b, d, m, x = (mpf(str(v)) for v in (l, a, b, d, m, x))
    f = density(l, a, b, d, m)
    # 右、左尾分別以 1/(α−β)、1/(α+β) 的速率衰減，分段後積分。
    def tail(start, sign):
        unit = 1 / (a - sign * b)
        stops = [start + sign * unit * k for k in (0, .25, 1, 3, 8, 20, 50, 120)]
        inside = [t for t in (m - d, m, m + d) if sign * (t - start) > 0]
        points = sorted(set(stops + inside), key=lambda t: sign * t)
        return quad(lambda t: f(t), points) * sign

    lower, upper = tail(x, -1), tail(x, 1)
    assert abs(lower + upper - 1) < mpf(10) ** -14, nstr(lower + upper, 20)
    print(*(nstr(v, 17) for v in (l, a, b, d, m, x, log(f(x)), log(lower), log(upper))), sep=", ")


for row in [
    (1, 2, 0.5, 1.5, 0.3, 1.2), (-0.5, 2, 0.5, 1.5, 0.3, 1.2), (-0.5, 0.7, -0.3, 0.2, 0, -9),
    (2.3, 1.5, -0.8, 0.4, 0, 1), (-3.5, 1, 0.9, 2, 0, 15), (0, 1, 0, 1, 0, 2.5),
    (1, 40, 30, 20, -1, 25), (0.3, 1, 0.2, 0.01, 0, 0.05), (-0.5, 5, 4.9, 3, 0, 60),
    (1.7, 2, 0.6, 0, 0.5, 2.5), (4, 3, -1, 0, 0, -6),
]:
    report(*row)
