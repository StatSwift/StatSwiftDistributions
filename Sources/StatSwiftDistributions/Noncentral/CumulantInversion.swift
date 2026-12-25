import Foundation

/// 內部使用的複數，只含反演積分需要的運算。
struct ComplexValue {
    var re, im: Double

    static func + (a: Self, b: Self) -> Self { .init(re: a.re + b.re, im: a.im + b.im) }
    static func * (a: Self, b: Self) -> Self {
        .init(re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re)
    }
    static func * (a: Double, b: Self) -> Self { .init(re: a * b.re, im: a * b.im) }

    var inverse: Self {
        let r = hypot(re, im)
        return .init(re: re / r / r, im: -im / r / r)
    }
    /// log(1 + z)，z 很小時保留相對精度。
    var logOnePlus: Self {
        let small = abs(re) + abs(im) < 0.5
        let modulus = small ? 0.5 * log1p(2 * re + re * re + im * im) : log(hypot(1 + re, im))
        return .init(re: modulus, im: atan2(im, 1 + re))
    }
}

/// 可在實軸外解析延拓的對數動差母函數 K(s) = log E exp(sX)。
protocol CumulantFunction {
    /// K(s) 有限的開區間，須包含零。端點可為無窮。
    var domain: (lower: Double, upper: Double) { get }
    /// K 與前三階導數，s 為區間內的實數。
    func values(_ s: Double) -> (Double, Double, Double, Double)
    /// K(c + d) − K(c)，d 為複數位移。
    func increment(from c: Double, by d: ComplexValue) -> ComplexValue
}

/// 沿著通過鞍點的曲線反演動差母函數。
///
/// 上尾為 (1/2πi) ∫ exp(K(s) − sx)/s ds，路徑與實軸交於 c > 0。下尾取 c < 0 並變號，密度不含 1/s。
/// c 選在被積函數沿實軸的最小值，沿虛部方向即為最大值，因此極小的尾機率仍保留相對精度。
/// 路徑兩端彎向 exp(−sx) 衰減的方向，只與實軸相交一次，不會跨過實軸上的奇異點。
enum CumulantInversion {
    enum Target { case density, lower, upper }

    static func logValue(_ function: some CumulantFunction, at x: Double, _ target: Target) throws -> Double {
        let c = try saddle(function, x, target)
        let (k0, k1, k2, k3) = function.values(c)
        let pole = target == .density ? 0 : 1 / c
        let second = k2 + pole * pole, third = k3 - 2 * pole * pole * pole
        let scale = 1 / sqrt(second)
        guard k0.isFinite, k1.isFinite, scale.isFinite, scale > 0 else {
            throw ProbabilityError.numerical("動差母函數反演的鞍點")
        }
        // 最陡下降路徑的曲率由三階導數決定。轉折方向另須使 exp(−sx) 衰減。
        let sign = x == 0 ? 0.0 : (x > 0 ? 1 : -1)
        let bend = sign * min(0.9, max(0.1, sign * third * scale * scale * scale / 3))

        func integrand(_ u: Double) throws -> (value: Double, size: Double) {
            let sh = sinh(u), ch = cosh(u)
            let half = sinh(0.5 * u)
            let d = ComplexValue(re: scale * bend * 2 * half * half, im: scale * sh)
            let e = function.increment(from: c, by: d) + (-x) * d
            var weight = ComplexValue(re: ch, im: -bend * sh)
            if target != .density { weight = weight * ComplexValue(re: 1 + d.re / c, im: d.im / c).inverse }
            let size = exp(e.re)
            if size == 0 { return (0, 0) }
            let value = size * (cos(e.im) * weight.re - sin(e.im) * weight.im)
            guard value.isFinite else { throw ProbabilityError.numerical("動差母函數反演") }
            return (value, size * hypot(weight.re, weight.im))
        }
        // 對共軛對稱，只計算正半軸。
        var evaluations = 0, magnitude = 1.0
        func pass(_ offset: Double, _ stride: Double) throws -> Double {
            var sum = CompensatedSum(), small = 0, u = offset
            while true {
                let (value, size) = try integrand(u)
                sum.add(value)
                magnitude += size
                small = size < 1e-18 ? small + 1 : 0
                if small >= 2 { return sum.value }
                u += stride
                evaluations += 1
                if evaluations & 1023 == 0 { try Task.checkCancellation() }
                guard u < 700, evaluations < 200_000 else {
                    throw ProbabilityError.didNotConverge("動差母函數反演的尾端")
                }
            }
        }
        var h = 0.5
        var sum = 0.5 + (try pass(h, h))
        for _ in 0..<12 {
            let middle = try pass(h / 2, h)
            let change = abs(middle - sum)
            sum += middle
            h /= 2
            // 解析函數的梯形法隨步幅減半快速收斂，前後差是較細一次誤差的保守估計。
            if change < 1e-11 * abs(sum) {
                // 正負相消過多時，捨入誤差會蓋過結果。
                guard sum > 1e-4 * magnitude else { throw ProbabilityError.numerical("動差母函數反演的相消") }
                return k0 - c * x + log(scale) + log(2 * h * sum) - log(2 * Double.pi)
                    - (target == .density ? 0 : log(abs(c)))
            }
        }
        throw ProbabilityError.didNotConverge("動差母函數反演")
    }

    /// 求 K(s) − sx − log|s|（密度不含最後一項）的唯一最小值。
    private static func saddle(
        _ function: some CumulantFunction, _ x: Double, _ target: Target
    ) throws -> Double {
        func slope(_ s: Double) -> Double {
            function.values(s).1 - x - (target == .density ? 0 : 1 / s)
        }
        let domain = function.domain
        let unit = 1 / sqrt(function.values(0).2)
        var l = target == .upper ? 0 : domain.lower
        var r = target == .lower ? 0 : domain.upper
        // 斜率遞增。端點為無窮時倍增搜尋。
        if !r.isFinite {
            r = unit
            while slope(r) < 0 {
                l = max(l, r)
                r *= 2
                guard r.isFinite else { throw ProbabilityError.numerical("鞍點上界") }
            }
        }
        if !l.isFinite {
            l = min(-unit, r - unit)
            while slope(l) > 0 {
                r = min(r, l)
                l *= 2
                guard l.isFinite else { throw ProbabilityError.numerical("鞍點下界") }
            }
        }
        let (first, last) = (l, r)
        for _ in 0..<2_100 {
            var mid = l + (r - l) / 2
            // 一端接近零時改用幾何平均，讓極小的鞍點也能保留相對精度。
            if l > 0 && r > 4 * l { mid = sqrt(l) * sqrt(r) }
            if r < 0 && l < 4 * r { mid = -sqrt(-l) * sqrt(-r) }
            if mid <= l || mid >= r { break }
            if slope(mid) < 0 { l = mid } else { r = mid }
            if r - l <= 1e-9 * abs(mid) && min(mid - first, last - mid) > 1e-6 * abs(mid) { return mid }
        }
        let s = l + (r - l) / 2
        guard s > first, s < last else { throw ProbabilityError.numerical("鞍點") }
        return s
    }
}
