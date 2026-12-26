"""卡方加權和的參考值。不使用動差母函數反演，也不使用 StatSwift 的程式。

執行 python3 Validation/references/weighted_chi_square.py，需要 mpmath、NumPy 與 SciPy。
正權重以 Ruben（1962）的中央卡方級數計算，正負權重並存時再對負權重部分的密度積分。
每列依序為權重、自由度、非中央參數、觀測值，以及密度、下尾、上尾的自然對數。
"""
import numpy as np
from mpmath import exp, gamma, gammainc, inf, log, mp, mpf, nstr
from numpy.polynomial.legendre import leggauss
from scipy.stats import chi2

mp.dps = 22
NODES, WEIGHTS = leggauss(40)


def grid(cuts):
    half = np.diff(cuts)[:, None] / 2
    middle = (cuts[1:] + cuts[:-1])[:, None] / 2
    return (middle + half * NODES).ravel(), (half * WEIGHTS).ravel()


def ruben(weights, df, shifts):
    """係數 a[k] 與尺度 b，Q/b 是自由度 h+2k 的中央卡方以 a[k] 混合。"""
    b = min(weights) * mpf("0.9")
    ratios = [1 - b / w for w in weights]
    a = [exp(-sum(shifts) / 2)]
    for w, n in zip(weights, df):
        a[0] *= (b / w) ** (n / 2)
    g = []
    while len(a) < 4000 and (len(a) < 20 or 1 - sum(a) > mpf(10) ** -20):
        k = len(a)
        value = sum(n * r ** k for n, r in zip(df, ratios)) / 2
        value += k * b * sum(d / w * r ** (k - 1) for d, w, r in zip(shifts, weights, ratios)) / 2
        g.append(value)
        a.append(sum(g[j] * a[k - 1 - j] for j in range(k)) / k)
    return a, b, sum(df)


def positive(series, x):
    a, b, h = series
    y = x / b
    density = lower = upper = mpf(0)
    for k, c in enumerate(a):
        n = h / 2 + k
        density += c * exp((n - 1) * log(y / 2) - y / 2) / gamma(n) / 2 / b
        lower += c * gammainc(n, 0, y / 2, regularized=True)
        upper += c * gammainc(n, y / 2, inf, regularized=True)
    return density, lower, upper


def signed(weights, df, shifts, x):
    """正負權重並存時 Q = P − N。令 N = max(0, −x) + v²，積分對 v 平滑。"""
    v, step = grid(np.linspace(0, 16, 33))
    start = max(0.0, -x)

    def parts(sign, at):
        chosen = [(w * sign, n, d) for w, n, d in zip(weights, df, shifts) if w * sign > 0]
        a, b, h = ruben(*([mpf(str(t)) for t in column] for column in zip(*chosen)))
        k = np.arange(len(a))
        a, b, n = np.array(a, dtype=float), float(b), float(h) / 2 + k
        y = np.asarray(at)[:, None] / b
        return ((a * chi2.pdf(y, 2 * n)).sum(1) / b, (a * chi2.cdf(y, 2 * n)).sum(1), (a * chi2.sf(y, 2 * n)).sum(1))

    weight = parts(-1, start + v * v)[0] * 2 * v * step
    density, lower, upper = (float((weight * p).sum()) for p in parts(1, x + start + v * v))
    if x < 0:
        upper += float(parts(-1, [-x])[1][0])
    return density, lower, upper


def law(weights, df, shifts, x):
    if min(weights) < 0:
        return signed(weights, df, shifts, x)
    columns = [[mpf(str(v)) for v in values] for values in (weights, df, shifts)]
    return positive(ruben(*columns), mpf(str(x)))


if __name__ == "__main__":
    for case in [
        ([0.6, 0.3, 0.1], [1, 1, 1], [0, 0, 0], 2),
        ([0.6, 0.3, 0.1], [2, 2, 2], [0, 0, 0], 6),
        ([0.7, 0.3], [1, 1], [6, 2], 15),
        ([0.7, 0.3], [1, 1], [6, 2], 0.01),
        ([5, 1, 0.2], [1, 2.5, 4], [0, 1.5, 0], 120),
        ([1, -0.5], [3, 4], [0, 0], 2),
        ([1, 0.4, -0.7], [2, 1, 3], [1, 0, 0.5], -3),
    ]:
        print(*case, *(nstr(log(v), 17) for v in law(*case)), flush=True)
