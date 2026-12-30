"""用 mpmath 產生二元標準常態矩形的獨立數值基準。只在重算測試常數時使用。"""
import mpmath as mp


def reference(a, b, c, d, rho):
    """輸入採原始 Double 的實際值，以便核對相近閾值。"""
    a, b, c, d, rho = map(mp.mpf, (a, b, c, d, rho))
    sd = mp.sqrt(1 - rho ** 2)

    def side(x, lo, hi):
        # 直接取兩個同向常態尾之差。選擇遠離 1 的一端。
        if lo + hi > 2 * rho * x:
            delta = mp.ncdf((rho * x - lo) / sd) - mp.ncdf((rho * x - hi) / sd)
        else:
            delta = mp.ncdf((hi - rho * x) / sd) - mp.ncdf((lo - rho * x) / sd)
        return mp.npdf(x) * delta

    def density(x, y):
        return mp.npdf(x) * mp.npdf((y - rho * x) / sd) / sd

    scale = side(min(max(0, a), b), c, d)
    probability = scale * mp.quad(lambda x: side(x, c, d) / scale, [a, b])
    derivative = density(a, c) - density(a, d) - density(b, c) + density(b, d)
    return (
        mp.log(probability),
        -side(a, c, d) / probability, side(b, c, d) / probability,
        -side(c, a, b) / probability, side(d, a, b) / probability,
        derivative / probability,
    )


if __name__ == "__main__":
    cases = [
        (-1.2, 0.7, 0.3, 1.8, 0.6),
        (-1.2, 0.7, 0.3, 1.8, -0.6),
        (39, 40, 35, 36, 0.45),
        (0.2, 0.2000000001, -0.7, -0.6999999999, 0.55),
    ]
    print("a b c d rho | logP da db dc dd drho")
    with mp.workdps(60):
        for item in cases:
            print(*item, "|", *(mp.nstr(x, 21) for x in reference(*item)))
