"""兩個相關常態乘積的參考值。以條件常態對其中一個變數積分，不使用 StatSwift 的程式。

執行 python3 Validation/references/product_normal.py，需要 mpmath。
每列依序為 μx、μy、σx、σy、ρ、觀測值，以及密度、下尾、上尾的自然對數。
"""
from mpmath import log, mp, mpf, ncdf, npdf, nstr, quad, sqrt

mp.dps = 25


def product(mx, my, sx, sy, rho, z):
    mx, my, sx, sy, rho, z = (mpf(str(v)) for v in (mx, my, sx, sy, rho, z))
    spread = sy * sqrt(1 - rho * rho)
    # x = ±exp(v)。給定 x 後，y 服從條件常態。
    def value(kind, sign):
        def f(v):
            x = sign * mp.exp(v)
            mean = my + rho * sy * (x - mx) / sx
            u = (z / x - mean) / spread
            weight = npdf((x - mx) / sx) / sx * abs(x)
            if kind == 0:
                return weight * npdf(u) / spread / abs(x)
            return weight * ncdf(u * sign * (1 if kind == 1 else -1))
        return quad(f, list(range(-60, -10, 10)) + [mpf(i) / 2 for i in range(-20, 11)])
    return [value(kind, 1) + value(kind, -1) for kind in range(3)]


if __name__ == "__main__":
    for case in [
        (0, 0, 1, 1, 0, 0.7),
        (0.5, 0.3, 1, 1, 0, -0.9898415),
        (0.5, 0.3, 1, 1, 0, 1.433774),
        (0.39, 0.42, 0.11, 0.15, 0.25, 0.31),
        (1, -2, 0.5, 2, -0.8, -9),
        (2, 3, 1, 1, 0.9, 40),
    ]:
        print(*case, *(nstr(log(v), 17) for v in product(*case)), flush=True)
