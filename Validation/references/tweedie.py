"""Tweedie（1 < p < 2）的參考值，不使用 StatSwift 的程式。

執行 python3 Validation/references/tweedie.py，需要 mpmath。
密度以 40 位數直接加總 Dunn 與 Smyth 的級數，上下尾另外對正規化不完全伽瑪函數加總。
每列依序為 μ、φ、p、x，以及密度、下尾、上尾的自然對數。
"""
from mpmath import exp, gammainc, inf, log, loggamma, mp, mpf, nstr

mp.dps = 40


def tweedie(mu, phi, p, x):
    mu, phi, p, x = (mpf(str(v)) for v in (mu, phi, p, x))
    rate = mu ** (2 - p) / (phi * (2 - p))
    alpha = (2 - p) / (p - 1)
    z = x / (phi * (p - 1) * mu ** (p - 1))
    density, lower, upper = mpf(0), exp(-rate), mpf(0)
    n, largest = 1, mpf(0)
    while True:
        weight = exp(n * log(rate) - rate - loggamma(n + 1))
        a = n * alpha
        term = weight * exp(a * log(z) - z - loggamma(a)) / x
        density += term
        lower += weight * gammainc(a, 0, z, regularized=True)
        upper += weight * gammainc(a, z, inf, regularized=True)
        largest = max(largest, term)
        if n > rate and term < largest * mpf(10) ** -30 and weight < upper * mpf(10) ** -30:
            return density, lower, upper
        n += 1


if __name__ == "__main__":
    for case in [
        (2, 1, 1.1, 1.3), (2, 1, 1.5, 1.3), (2, 1, 1.9, 1.3),
        (0.4, 2.5, 1.5, 0.001), (10, 0.3, 1.3, 45), (3, 0.02, 1.7, 2.2),
    ]:
        print(*case, *(nstr(log(v), 17) for v in tweedie(*case)), flush=True)
