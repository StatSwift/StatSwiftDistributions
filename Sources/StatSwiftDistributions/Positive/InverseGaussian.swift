import Foundation

extension PositiveMath {
    /// R(x) = Φ(−x)/φ(x)。大正數用 Laplace 連分數，避開對數常態尾與平方項相消。
    static func logMills(_ x: Double) throws -> Double {
        if x < 5 {
            return try ProbabilityMath.normalTails(x).logUpper + 0.5 * x * x + ProbabilityMath.halfLogTwoPi
        }
        var r = 0.0
        for j in (1...48).reversed() { r = 1 / (x + Double(j) * r) }
        return log(r)
    }

    /// log(R(a) − R(b))，a ≥ −1。另傳 log(b−a)，使兩端捨入成相同值時仍能求出差。
    static func logMillsGap(_ a: Double, _ b: Double, logWidth: Double) throws -> Double {
        if b == .infinity { return try logMills(a) }
        if a >= 5 {
            // 連分數各層同時傳遞兩端值和除差，最後一層在對數尺度組合。
            var u = 0.0, v = 0.0, gap = 0.0
            for j in (2...48).reversed() {
                let k = Double(j)
                u = 1 / (a + k * u)
                v = 1 / (b + k * v)
                gap = u * v * (1 - k * gap)
            }
            return logWidth - log(a + u) - log(b + v) + log1p(-gap)
        }
        if logWidth < -7 {
            let m = 0.5 * (a + b)
            let mills = exp(try logMills(m))
            let d1 = 1 - m * mills
            let d3 = (m * m + 2) - (m * m + 3) * m * mills
            return logWidth + log(d1 + exp(2 * logWidth) * d3 / 24)
        }
        let left = try logMills(a)
        return try left + RandomMath.logComplement(logMills(b) - left)
    }

    static func asinhExp(_ t: Double) -> Double { t > 20 ? t + logTwo : asinh(exp(t)) }
}

struct PositiveInverseGaussian: PositiveKernel {
    let mean, shape: Double
    let reciprocal: Bool

    /// 令 y 為取倒數前的值，r = √(λ/y)，s = r y/μ。回傳 s−r、s+r、log(2r)。
    private func coordinates(_ x: Double) -> (Double, Double, Double) {
        let logY = reciprocal ? -log(x) : log(x)
        let delta = reciprocal ? logY - log(mean) : ProbabilityMath.logRatio(x, mean)
        let logR = 0.5 * (log(shape) - logY)
        let larger = logR + max(0, delta)
        let magnitude = exp(larger + RandomMath.logComplement(-abs(delta)))
        let b = exp(larger + log1p(exp(-abs(delta))))
        return (delta < 0 ? -magnitude : magnitude, b, PositiveMath.logTwo + logR)
    }

    func logPDF(_ x: Double) -> Double {
        if x == 0 { return -.infinity }
        let a = coordinates(x).0
        let power = reciprocal ? -0.5 : -1.5
        return 0.5 * log(shape) + power * log(x) - ProbabilityMath.halfLogTwoPi - 0.5 * a * a
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let (a, b, logWidth) = coordinates(x)
        let phi = -0.5 * a * a - ProbabilityMath.halfLogTwoPi
        if a <= -1 {
            let lower = try ProbabilityMath.logAdd(ProbabilityMath.normalTails(a).logLower, phi + PositiveMath.logMills(b))
            return try .fromLog(lower, upper: reciprocal)
        }
        let upper = try phi + PositiveMath.logMillsGap(a, b, logWidth: logWidth)
        return try .fromLog(upper, upper: !reciprocal)
    }

    func moments() throws -> DistributionMoments {
        if !reciprocal { return try .init(mean, exp(3 * log(mean) - log(shape))) }
        let numerator = ProbabilityMath.logAdd(-log(mean), PositiveMath.logTwo - log(shape))
        return try .init(1 / mean + 1 / shape, exp(numerator - log(shape)))
    }

    func draw(_ rng: inout SimulationRNG) -> Double {
        // Michael–Schucany–Haas 的兩根以 μ exp(±t) 表示，避免計算較小根時相消。
        let z = abs(rng.standardNormal())
        let t = 2 * PositiveMath.asinhExp(log(z) + 0.5 * ProbabilityMath.logRatio(mean, shape) - PositiveMath.logTwo)
        let logY = log(mean) + (rng.uniform() < RandomMath.logistic(t) ? -t : t)
        return exp(reciprocal ? -logY : logY)
    }
}
