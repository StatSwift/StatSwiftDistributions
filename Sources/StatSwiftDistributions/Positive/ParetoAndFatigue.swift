import Foundation

struct PositivePareto: PositiveKernel {
    let shape, scale: Double
    var right: Double { shape < 0 ? -scale / shape : .infinity }

    private func logHazardIntegral(_ x: Double) -> Double {
        let ratio = ProbabilityMath.logRatio(x, scale)
        if shape == 0 { return ratio }
        let z = log(abs(shape)) + ratio
        if z < -36 { return ratio }
        if shape > 0 { return PositiveMath.logSoftplus(z) - log(shape) }
        // 靠近有限端點改用剩餘距離，避免 ξx/s 捨入為 −1。
        let inner = z > -0.5 && right.isFinite
            ? ProbabilityMath.logRatio(right - x, right)
            : RandomMath.logComplement(z)
        return log(-inner) - log(-shape)
    }

    func logPDF(_ x: Double) -> Double {
        if x == 0 || shape == -1 { return -log(scale) }
        if x == right { return shape < -1 ? .infinity : -.infinity }
        let value = exp(log(abs(1 + shape)) + logHazardIntegral(x))
        return -log(scale) + (shape < -1 ? value : -value)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        try PositiveMath.hazardTails(logHazardIntegral(x))
    }

    func inverse(_ target: PositiveTarget) -> Double {
        if shape == 0 { return -target.logUpper * scale }
        let y = -shape * target.logUpper
        if abs(y) < 1e-6 {
            let adjustment = y == 0 ? 1 : expm1(y) / y
            return min(right, scale * (-target.logUpper * adjustment))
        }
        if shape < 0 && right.isFinite { return right * -expm1(y) }
        let logValue = y > 36 ? y : log(abs(expm1(y)))
        return min(right, exp(log(scale) + logValue - log(abs(shape))))
    }

    func moments() throws -> DistributionMoments {
        if shape >= 1 { return try .init(nil, nil) }
        let mean = scale / (1 - shape)
        if shape >= 0.5 { return try .init(mean, nil) }
        let logDenominator = shape >= 0 ? log1p(-2 * shape) : ProbabilityMath.softplus(PositiveMath.logTwo + log(-shape))
        return try .init(mean, exp(2 * log(mean) - logDenominator))
    }
}

/// Birnbaum–Saunders：log(X/scale) = 2 asinh(shape × Z/2)，Z 是標準常態。
struct PositiveFatigue: PositiveKernel {
    let shape, scale: Double

    private func standard(_ logRatio: Double) -> Double {
        let r = abs(logRatio)
        let z = exp(0.5 * r + RandomMath.logComplement(-r) - log(shape))
        return logRatio < 0 ? -z : z
    }

    func logPDF(_ x: Double) -> Double {
        if x == 0 { return -.infinity }
        let r = ProbabilityMath.logRatio(x, scale), z = standard(r)
        let logCosh = 0.5 * abs(r) + log1p(exp(-abs(r))) - PositiveMath.logTwo
        return logCosh - log(shape) - log(x) - ProbabilityMath.halfLogTwoPi - 0.5 * z * z
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        try ProbabilityMath.normalTails(standard(ProbabilityMath.logRatio(x, scale)))
    }

    private func transform(_ z: Double) -> Double {
        if z == 0 { return scale }
        let d = 2 * PositiveMath.asinhExp(log(abs(z)) + log(shape) - PositiveMath.logTwo)
        return PositiveMath.scaled(scale, z < 0 ? -d : d)
    }

    func inverse(_ target: PositiveTarget) throws -> Double {
        let upper = target.logUpper < target.logLower
        let p = exp(min(target.logLower, target.logUpper))
        return try transform(ContinuousDistribution.normal().quantile(p, upperTail: upper))
    }

    func moments() throws -> DistributionMoments {
        let logA = log(shape), logS = log(scale)
        let m = logS + ProbabilityMath.softplus(2 * logA - PositiveMath.logTwo)
        let v = 2 * (logS + logA) + ProbabilityMath.softplus(2 * logA + log(1.25))
        return try PositiveMath.fromLogMoments(m, v)
    }

    func draw(_ rng: inout SimulationRNG) -> Double { transform(rng.standardNormal()) }
}
