import Foundation

/// 8 點 Gauss–Legendre 積分。比較整段與兩半的估計，僅細分未達局部容許誤差的區間。
enum PositiveQuadrature {
    private static let rule = [
        (0.1834346424956498, 0.3626837833783620),
        (0.5255324099163290, 0.3137066458778873),
        (0.7966664774136267, 0.2223810344533745),
        (0.9602898564975363, 0.1012285362903763)
    ]

    /// 對數凹的被積函數。從峰值向兩側擴展，至相對高度小於 exp(−52)。
    static func logIntegral(
        peak: Double, splitAt: Double? = nil, _ logValue: (Double) throws -> Double
    ) throws -> Double {
        let center = try logValue(peak)
        guard center.isFinite else { throw ProbabilityError.numerical("正值分配積分峰值") }
        var mass = 0.0
        for direction in [-1.0, 1.0] {
            var w = 1.0
            for _ in 0..<64 {
                if try logValue(peak + direction * w) < center - 52 { break }
                w *= 2
            }
            guard try logValue(peak + direction * w) < center - 52 else {
                throw ProbabilityError.didNotConverge("正值分配積分範圍")
            }
            // 相減前的對數值決定可達的解析度，不能要求小於其捨入誤差。
            let tolerance = max(2e-13, 8 * center.ulp)
            func integrand(_ t: Double) throws -> Double { exp(try logValue(peak + direction * t) - center) }
            if let splitAt, (splitAt - peak) * direction > 0, abs(splitAt - peak) < w {
                let mid = abs(splitAt - peak)
                mass += try integrate(0, mid, tolerance: tolerance, integrand)
                mass += try integrate(mid, w, tolerance: tolerance, integrand)
            } else {
                mass += try integrate(0, w, tolerance: tolerance, integrand)
            }
        }
        guard mass > 0 else { throw ProbabilityError.numerical("正值分配積分寬度") }
        return center + log(mass)
    }

    static func integrate(
        _ lower: Double, _ upper: Double, tolerance: Double = 2e-13,
        _ f: (Double) throws -> Double
    ) throws -> Double {
        guard lower < upper else { return 0 }
        var panels = 0
        func estimate(_ a: Double, _ b: Double) throws -> Double {
            panels += 1
            guard panels <= 50_000 else { throw ProbabilityError.didNotConverge("正值分配積分") }
            if panels & 255 == 0 { try Task.checkCancellation() }
            let center = 0.5 * (a + b), half = 0.5 * (b - a)
            var sum = CompensatedSum()
            for (node, weight) in rule {
                let d = node * half
                sum.add(try weight * (f(center - d) + f(center + d)))
            }
            let value = half * sum.value
            guard value.isFinite else { throw ProbabilityError.numerical("正值分配積分") }
            return value
        }
        func split(_ a: Double, _ b: Double, _ whole: Double, _ tol: Double, _ depth: Int) throws -> Double {
            let mid = 0.5 * (a + b)
            let left = try estimate(a, mid), right = try estimate(mid, b)
            let sum = left + right
            if abs(sum - whole) <= tol + tolerance * abs(sum) { return sum }
            guard depth > 0 else { throw ProbabilityError.didNotConverge("正值分配積分") }
            return try split(a, mid, left, 0.5 * tol, depth - 1) + split(mid, b, right, 0.5 * tol, depth - 1)
        }
        return try split(lower, upper, estimate(lower, upper), tolerance, 28)
    }
}
