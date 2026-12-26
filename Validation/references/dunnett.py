"""多對一比較分配的參考值。以固定節點的 Gauss–Legendre 積分計算，不使用 StatSwift 的程式。

執行 python3 Validation/references/dunnett.py，需要 NumPy 與 SciPy。
每列依序為 λ、自由度、觀測值、是否雙尾，以及密度、下尾、上尾的自然對數。
"""
import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import gammaln, ndtr

NODES, WEIGHTS = leggauss(40)


def grid(cuts):
    half = np.diff(cuts)[:, None] / 2
    middle = (cuts[1:] + cuts[:-1])[:, None] / 2
    return (middle + half * NODES).ravel(), (half * WEIGHTS).ravel()


def normal_density(x):
    return np.exp(-x * x / 2) / math.sqrt(2 * math.pi)


def dunnett(loadings, df, x, two_sided):
    z, weight = grid(np.linspace(-14, 14, 57))
    if math.isinf(df):
        s, outer = np.array([1.0]), np.array([1.0])
    else:
        sd = 1 / math.sqrt(2 * df)
        s, outer = grid(np.linspace(max(0, 1 - 14 * sd), 1 + 14 * sd, 41))
        constant = math.log(2) + df / 2 * math.log(df / 2) - gammaln(df / 2)
        outer = outer * np.exp(constant + (df - 1) * np.log(s) - df * s * s / 2)
    y = (x * s)[:, None]
    inside, outside, density = [], [], []
    for loading in loadings:
        spread = math.sqrt(1 - loading * loading)
        b = (y - loading * z) / spread
        if two_sided:
            a = (-y - loading * z) / spread
            inside.append(ndtr(b) - ndtr(a))
            outside.append(ndtr(-b) + ndtr(a))
            density.append((normal_density(a) + normal_density(b)) / spread)
        else:
            inside.append(ndtr(b))
            outside.append(ndtr(-b))
            density.append(normal_density(b) / spread)
    lower = np.prod(inside, axis=0)
    upper = -np.expm1(sum(np.log1p(-np.minimum(q, 1 - 1e-16)) for q in outside))
    k = len(loadings)
    total = sum(density[i] * np.prod([inside[j] for j in range(k) if j != i], axis=0) for i in range(k))
    joint = outer[:, None] * weight * normal_density(z)
    return [math.log((joint * v).sum()) for v in (total * s[:, None], lower, upper)]


def sizes(control, treatments):
    return [math.sqrt(n / (n + control)) for n in treatments]


if __name__ == "__main__":
    cases = [
        (sizes(1, [1] * 3), 20, 2.54, True),
        (sizes(1, [1] * 4), 30, 2.25, False),
        (sizes(12, [8, 10, 15]), 41, 2.4, True),
        (sizes(12, [8, 10, 15]), 41, -0.5, False),
        (sizes(20, [5, 40]), 7.5, 4.5, False),
        ([0.9, -0.6, 0.2, 0], 12, 1.7, False),
        (sizes(1, [1] * 9), math.inf, 2.7, True),
        (sizes(6, [6, 6]), 15, 0.05, True),
    ]
    for loadings, df, x, two_sided in cases:
        print(loadings, df, x, two_sided, *dunnett(loadings, df, x, two_sided))
