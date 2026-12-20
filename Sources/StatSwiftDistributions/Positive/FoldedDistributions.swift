import Foundation

struct PositiveFoldedNormal: PositiveKernel {
    let mean, sd: Double

    private func endpoints(_ x: Double) -> (Double, Double) {
        let sum = mean + x
        return ((x - mean) / sd, -(sum.isFinite ? sum / sd : mean / sd + x / sd))
    }

    func logPDF(_ x: Double) -> Double {
        let (a, b) = endpoints(x)
        return ProbabilityMath.logAdd(-0.5 * a * a, -0.5 * b * b) - ProbabilityMath.halfLogTwoPi - log(sd)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let k = mean / sd, h = x / sd
        if h * (1 + k) < 0.03 {
            // 對稱積分 exp(−u²/2) cosh(ku)。窄區間直接減兩個常態機率會丟失有效位數。
            let v = h * h, w = (k * h) * (k * h)
            let c2 = (w - v) / 6
            let c4 = (w * w - 6 * w * v + 3 * v * v) / 120
            let c6 = ((w - 15 * v) * w * w + (45 * w - 15 * v) * v * v) / 5040
            let base = PositiveMath.logTwo + ProbabilityMath.logRatio(x, sd) - ProbabilityMath.halfLogTwoPi
            return try .fromLog(base - 0.5 * k * k + log1p(c2 + c4 + c6))
        }
        let (a, b) = endpoints(x)
        let high = try ProbabilityMath.normalTails(a)
        let low = try ProbabilityMath.normalTails(b).logLower
        let logUpper = ProbabilityMath.logAdd(high.logUpper, low)
        if logUpper <= -PositiveMath.logTwo { return try .fromLog(logUpper, upper: true) }
        if low >= high.logLower { return try .fromLog(high.logLower) }
        return try .fromLog(high.logLower + RandomMath.logComplement(low - high.logLower))
    }

    func moments() throws -> DistributionMoments {
        let z = mean / sd
        if z > 38 { return try .init(mean, sd * sd) }
        let excess = sqrt(2 / Double.pi) * exp(-0.5 * z * z) - z * erfc(z / sqrt(2))
        return try .init(mean + sd * excess, (1 - excess * (2 * z + excess)) * sd * sd)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        abs(try rng.normal(mean: mean, standardDeviation: sd))
    }
}

struct PositiveFoldedCauchy: PositiveKernel {
    let location, scale: Double

    func logPDF(_ x: Double) -> Double {
        let a = ProbabilityMath.logRatio(abs(x - location), scale)
        let b = ProbabilityMath.logAdd(log(x), log(location)) - log(scale)
        let both = ProbabilityMath.logAdd(-ProbabilityMath.softplus(2 * a), -ProbabilityMath.softplus(2 * b))
        return both - log(Double.pi) - log(scale)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        // F = atan2(2sx, s² + (m−x)(m+x)) / π。正負號決定要計算哪一尾。
        let size = max(x, location, scale)
        let s = scale / size, z = x / size, m = location / size
        let denominator = s * s + ((location - x) / size) * (m + z)
        let numerator = 2 * s * z
        let logAngle: Double
        if denominator == 0 { return try .fromLog(-PositiveMath.logTwo) }
        if numerator < Double.leastNormalMagnitude {
            logAngle = PositiveMath.logTwo + log(scale) + log(x) - 2 * log(size) - log(abs(denominator))
        } else {
            logAngle = log(atan2(numerator, abs(denominator)))
        }
        return try .fromLog(logAngle - log(Double.pi), upper: denominator < 0)
    }

    func moments() throws -> DistributionMoments { try .init(nil, nil) }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        abs(try rng.cauchy(location: location, scale: scale))
    }
}

struct PositiveHalfLogistic: PositiveKernel {
    let scale: Double

    func logPDF(_ x: Double) -> Double {
        let z = x / scale
        return PositiveMath.logTwo - log(scale) - z - 2 * log1p(exp(-z))
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let z = x / scale
        if z < 1e-8 { return try .fromLog(ProbabilityMath.logRatio(x, scale) - PositiveMath.logTwo) }
        if z < 1 { return try .fromLog(log(tanh(0.5 * z))) }
        return try .fromLog(PositiveMath.logTwo - ProbabilityMath.softplus(z), upper: true)
    }

    func inverse(_ t: PositiveTarget) -> Double {
        scale * (log1p(exp(t.logLower)) - t.logUpper)
    }

    func moments() throws -> DistributionMoments {
        let m = 2 * PositiveMath.logTwo
        return try .init(scale * m, (Double.pi * .pi / 3 - m * m) * scale * scale)
    }
}
