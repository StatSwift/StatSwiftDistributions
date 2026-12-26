"""以 t 密度積分和封閉解檢查極大自由度。需求為 mpmath 1.3 或以上。
預設列印 Swift 測試的參考值。傳入以 LargeShapeProbe.swift 匯出的 TSV 可驗算更多點。
"""
from pathlib import Path
import sys
from mpmath import mp

mp.dps = 85
degrees = ("30", "1e6", "1e9", "1e12", "1e15", "1e18")


def distribution(df):
    v = mp.mpf(df)
    c = mp.exp(mp.loggamma((v+1)/2) - mp.loggamma(v/2) - mp.log(v*mp.pi)/2)

    def density(t):
        return c * mp.exp(-(v+1)/2 * mp.log1p(t*t/v))

    def upper(t):
        # 換元 u = x − t 並取出密度常數，避免 1 減去接近 1 的數。
        core = mp.log1p(t*t/v)
        return density(t) * mp.quad(
            lambda u: mp.exp(-(v+1)/2 * (mp.log1p((t+u)**2/v)-core)), [0, 1, mp.inf])

    def quantile():
        q = mp.mpf(2)
        for _ in range(16):
            # 只在 0.975 附近由中央向外積分。
            step = (mp.mpf("0.475") - mp.quad(density,[0,q])) / density(q)
            q += step
            if abs(step) < mp.mpf("1e-50"):
                return q
        raise ValueError("分位數尚未收斂")

    return upper, quantile


def main():
    if len(sys.argv) == 1:
        for df in degrees:
            tail, quantile = distribution(df)
            print(df,mp.nstr(tail(mp.mpf("1.96")),30),mp.nstr(quantile(),30))
        return
    maximum = {"logTail": mp.mpf(0), "quantile": mp.mpf(0)}
    values = {}
    for line in Path(sys.argv[1]).read_text().splitlines():
        kind, df, position, actual = line.split("\t")
        x = mp.mpf(float(position))
        key = (kind,df,x)
        if key in values:
            raise ValueError("重複的案例")
        tail, quantile = distribution(mp.mpf(float(df)))
        if kind == "logTail":
            expected = mp.log(tail(x))
            bound = mp.mpf("2e-13") * max(1, abs(expected))
        elif kind == "quantile" and x == mp.mpf(float(0.975)):
            expected = quantile()
            bound = mp.mpf("2e-13")
        else:
            raise ValueError(key)
        error = abs(mp.mpf(float(actual))-expected)
        if not error <= bound:
            raise ValueError((key,actual,mp.nstr(expected,22),mp.nstr(error,8)))
        maximum[kind] = max(maximum[kind],error)
        values[key] = actual
    expected_count = len(degrees) * 10
    if len(values) != expected_count:
        raise ValueError(f"案例數不是 {expected_count}")
    print("案例",len(values),"最大絕對差", {k:mp.nstr(v,10) for k,v in maximum.items()})


if __name__ == "__main__":
    main()
