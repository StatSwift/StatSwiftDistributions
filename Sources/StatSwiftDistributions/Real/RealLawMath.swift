import Foundation

/// 保存較小的機率，避免在 1 − p 失去精度時反解錯誤的一尾。
struct RealQuantile {
    let upper: Bool
    let u: Double
    let logU: Double
    let logLower: Double
    let logUpper: Double

    init(_ p: Double, upperTail: Bool) throws {
        guard p >= 0, p <= 1 else { throw ProbabilityError.invalidParameter("分位機率") }
        upper = p <= 0.5 ? upperTail : !upperTail
        u = min(p, 1 - p)
        logU = log(u)
        logLower = upper ? log1p(-u) : logU
        logUpper = upper ? logU : log1p(-u)
    }

    var sign: Double { upper ? 1 : -1 }

    func solve(_ lower: Double, _ upperBound: Double, tails: (Double) throws -> ProbabilityTails) throws -> Double {
        try RealLawMath.bisect(lower, upperBound) { x in
            let t = try tails(x)
            return upper ? t.logUpper > logU : t.logLower < logU
        }
    }
}

enum RealLawMath {
    static let logTwo = log(2.0)
    static let logPi = log(Double.pi)
    static let euler = 0.57721566490153286

    static func standardized(_ x: Double, _ m: Double, _ s: Double) -> Double {
        let d = x - m
        return d.isFinite ? d / s : x / s - m / s
    }

    static func finite(_ x: Double) throws -> Double {
        guard x.isFinite else { throw ProbabilityError.numerical("分位數") }
        return x
    }

    static func logNormal(_ z: Double) -> Double {
        -ProbabilityMath.halfLogTwoPi - 0.5 * z * z
    }

    static func logCosh(_ z: Double) -> Double {
        abs(z) + log1p(exp(-2 * abs(z))) - logTwo
    }

    static func logDifference(_ logA: Double, _ logB: Double) -> Double {
        if logA == logB { return -.infinity }
        return logA + RandomMath.logComplement(logB - logA)
    }

    /// 由 log(t) 直接計算 1 − exp(−t)，含 t 已經下溢的情形。
    static func exponentialTails(_ logT: Double) throws -> ProbabilityTails {
        logT < -36 ? try .fromLog(logT) : try .fromLog(-exp(logT), upper: true)
    }

    /// 對數域的 x − sin x，用於靠近支撐集端點的三次小量。
    static func logAngleDifference(_ x: Double) -> Double {
        if x > 0.25 { return log(x - sin(x)) }
        let t = x * x
        var s = 1.0 / 6_227_020_800
        for coefficient in [-1.0 / 39_916_800, 1.0 / 362_880, -1.0 / 5_040, 1.0 / 120, -1.0 / 6] {
            s = coefficient + s * t
        }
        return 3 * log(x) + log(-s)
    }

    /// 二分法同時供隱函數與雙尾分位數使用。解過大時回報數值錯誤。
    static func bisect(_ lower: Double, _ upper: Double, below: (Double) throws -> Bool) throws -> Double {
        var l = lower.isFinite ? lower : -1
        var r = upper.isFinite ? upper : 1
        if !lower.isFinite {
            while try !below(l) {
                if l == -Double.greatestFiniteMagnitude { throw ProbabilityError.numerical("下界") }
                l = max(-Double.greatestFiniteMagnitude, 2 * l)
            }
        }
        if !upper.isFinite {
            while try below(r) {
                if r == Double.greatestFiniteMagnitude { throw ProbabilityError.numerical("上界") }
                r = min(Double.greatestFiniteMagnitude, 2 * r)
            }
        }
        for _ in 0..<2_200 {
            let mid = l / 2 + r / 2
            if mid <= l || mid >= r { return r }
            if try below(mid) { l = mid } else { r = mid }
        }
        throw ProbabilityError.didNotConverge("二分法")
    }

    /// 正引數的 ψ 與 ψ₁。用遞迴移到 x ≥ 16 再用 Stirling 展開。
    static func logGammaMoments(_ a: Double) -> (Double, Double) {
        var x = a, mean = CompensatedSum(), variance = CompensatedSum()
        while x < 16 {
            mean.add(-1 / x)
            variance.add(1 / x / x)
            x += 1
        }
        let r = 1 / x, t = r * r
        mean.add(log(x) - r / 2 - t * (1.0 / 12 - t * (1.0 / 120 - t * (1.0 / 252 - t * (1.0 / 240 - t / 132)))))
        let p = 1.0 / 6 - t * (1.0 / 30 - t * (1.0 / 42 - t * (1.0 / 30 - t * (5.0 / 66 - t * 691 / 2730))))
        variance.add(r + t * (0.5 + r * p))
        return (mean.value, variance.value)
    }

    /// 回傳 log Γ(1+x) 及 [log Γ(1+2x) − 2 log Γ(1+x)] / x²。
    /// x 接近 0 時直接以 ζ 級數消去同階項。
    static func gammaExpansion(_ x: Double) -> (Double, Double) {
        if abs(x) > 0.05 {
            let a = DistributionFunctions.logGammaPositive(1 + x)
            return (a, (DistributionFunctions.logGammaPositive(1 + 2 * x) - 2 * a) / x / x)
        }
        let zeta = [
            1.6449340668482264, 1.2020569031595943, 1.0823232337111381, 1.036927755143370,
            1.0173430619844492, 1.008349277381923, 1.0040773561979443, 1.0020083928260821,
            1.000994575127818, 1.0004941886041194, 1.000246086553308, 1.0001227133475785,
            1.0000612481350588, 1.000030588236307, 1.0000152822594086, 1.000007637197638,
            1.000003817293265
        ]
        var first = 0.0, delta = 0.0
        for i in zeta.indices.reversed() {
            let n = i + 2, c = zeta[i] / Double(n)
            first = c - x * first
            delta = Double((1 << n) - 2) * c - x * delta
        }
        return (x * (x * first - euler), delta)
    }
}

/// 對平滑的非負函數逐段做 Gauss–Legendre 積分，並比較二等分前後的結果。
enum RealQuadrature {
    // 八點公式的正節點和相應權重。
    private static let rule = [
        (0.1834346424956498, 0.3626837833783620),
        (0.5255324099163290, 0.3137066458778873),
        (0.7966664774136267, 0.2223810344533745),
        (0.9602898564975363, 0.1012285362903763)
    ]

    static func integrate(_ cuts: [Double], tolerance: Double = 5e-14, _ f: (Double) throws -> Double) throws -> Double {
        var evaluations = 0
        func panel(_ a: Double, _ b: Double) throws -> Double {
            evaluations += 1
            guard evaluations < 20_000 else { throw ProbabilityError.didNotConverge("高斯積分") }
            let h = (b - a) / 2, m = a + h
            var sum = CompensatedSum()
            for (x,w) in rule {
                let pair = try f(m - h * x) + f(m + h * x)
                sum.add(w * pair)
            }
            let result = h * sum.value
            guard result.isFinite else { throw ProbabilityError.numerical("高斯積分") }
            return result
        }
        func refine(_ a: Double, _ b: Double, _ whole: Double, _ epsilon: Double, _ depth: Int) throws -> Double {
            let mid = a / 2 + b / 2
            if mid <= a || mid >= b { return whole }
            let left = try panel(a,mid), right = try panel(mid,b)
            let value = left + right
            if abs(value - whole) <= max(epsilon, tolerance * abs(value)) { return value }
            guard depth < 48 else { throw ProbabilityError.didNotConverge("高斯積分") }
            return try refine(a,mid,left,epsilon / 2,depth + 1) + refine(mid,b,right,epsilon / 2,depth + 1)
        }
        // 依全部分段的量級分配容許誤差，避免微小尾段在捨入誤差下過度細分。
        var panels: [(Double,Double,Double)] = []
        var scale = CompensatedSum(), sum = CompensatedSum()
        for (a,b) in zip(cuts, cuts.dropFirst()) where b > a {
            let area = try panel(a,b)
            panels.append((a,b,area))
            scale.add(abs(area))
        }
        let epsilon = scale.value * tolerance / Double(max(1,panels.count))
        for (a,b,area) in panels {
            sum.add(try refine(a,b,area,epsilon,0))
        }
        return sum.value
    }
}
