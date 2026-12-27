"""多元常態與多元 t 矩形機率的參考值。

一階自迴歸相關 ρ^|i−j| 的常態向量是馬可夫鏈，機率可化為連續的一維積分。
三維一般相關使用條件化後的二重積分。t 另對 √(χ²/ν) 積分。
全部使用固定的 Gauss–Legendre 節點，和 Swift 的格點法不同。需要 numpy 與 scipy。
"""
import numpy as np
from scipy.special import gammaln, ndtr

X, W = np.polynomial.legendre.leggauss(120)


def nodes(a, b):
    return 0.5 * (b - a) * X + 0.5 * (a + b), 0.5 * (b - a) * W


def phi(z):
    return np.exp(-0.5 * z * z) / np.sqrt(2 * np.pi)


def chain(a, b, rho):
    """有限界限的一階自迴歸鏈，由最後一個座標往前積分。"""
    sd = np.sqrt(1 - rho * rho)
    grids = [nodes(max(l, -12), min(u, 12)) for l, u in zip(a, b)]
    value = None
    for i in range(len(a) - 1, 0, -1):
        x = grids[i - 1][0]
        if value is None:
            value = ndtr((b[i] - rho * x) / sd) - ndtr((a[i] - rho * x) / sd)
        else:
            y, w = grids[i]
            value = phi((y[None, :] - rho * x[:, None]) / sd) / sd @ (w * value)
    x, w = grids[0]
    return float(np.sum(w * phi(x) * value))


def trivariate(a, b, r):
    l = np.linalg.cholesky(np.array(r, float))
    x, wx = nodes(max(a[0], -12), min(b[0], 12))
    total = 0
    for xi, wi in zip(x, wx):
        lo, hi = (a[1] - l[1, 0] * xi) / l[1, 1], (b[1] - l[1, 0] * xi) / l[1, 1]
        y, wy = nodes(max(lo, -12), max(max(lo, -12), min(hi, 12)))
        s = l[2, 0] * xi + l[2, 1] * y
        total += wi * phi(xi) * np.sum(wy * phi(y) * (ndtr((b[2] - s) / l[2, 2]) - ndtr((a[2] - s) / l[2, 2])))
    return float(total)


def student(f, a, b, nu):
    """對 log S 積分，S = √(χ²_ν/ν)。"""
    t, w = nodes(-14 / np.sqrt(nu) - 24 / nu, 1.2 + 4 / nu if nu < 10 else 9 / np.sqrt(nu))
    c = np.log(2) + nu / 2 * np.log(nu / 2) - gammaln(nu / 2)
    d = np.exp(c + nu * t - nu / 2 * np.exp(2 * t))
    return sum(wi * di * f(a * np.exp(ti), b * np.exp(ti)) for wi, di, ti in zip(w, d, t))


if __name__ == "__main__":
    for d in (5, 10, 20):
        a, b = np.full(d, -1.5), np.linspace(1, 3, d)
        f = lambda a, b: chain(a, b, 0.6)
        print(d, "normal %.15f" % f(a, b), "t7 %.15f" % student(f, a, b, 7))
    r = [[1, 3 / 5, 1 / 3], [3 / 5, 1, 11 / 15], [1 / 3, 11 / 15, 1]]
    f = lambda a, b: trivariate(a, b, r)
    a, b = np.full(3, -np.inf), np.array([1.0, 4, 2])
    print("trivariate %.15f" % f(a, b), "t5 %.15f" % student(f, a, b, 5))
    f = lambda a, b: chain(a, b, -0.7)
    a, b = np.full(2, -np.inf), np.array([0.5, 1.2])
    print("bivariate %.15f" % f(a, b), "t3 %.15f" % student(f, a, b, 3))
    a, b = np.array([4.0, 5]), np.array([6.0, 9])
    print("tail %.15e" % f(-b, a * 0 - a), "%.15e" % chain(a, b, 0.5))
