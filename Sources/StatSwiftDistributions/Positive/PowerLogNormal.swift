import Foundation

/// P(X>x) = Φ(−z)^power，其中 z = (log x − logMean) / logSD。
struct PositivePowerLogNormal: PositiveKernel {
    let power, logMean, logSD: Double

    private func logH(_ z: Double) throws -> Double {
        if z < -8 { return try log(power) + ProbabilityMath.normalTails(z).logLower }
        if z > 1e150 { return log(power) + 2 * log(z) - PositiveMath.logTwo }
        return try log(power) + log(-ProbabilityMath.normalTails(z).logUpper)
    }

    private func logStandardDensity(_ z: Double) throws -> Double {
        if !z.isFinite { return -.infinity }
        let logHazard = z < 0
            ? try -0.5 * z * z - ProbabilityMath.halfLogTwoPi - ProbabilityMath.normalTails(z).logUpper
            : try -PositiveMath.logMills(z)
        return try log(power) + logHazard - exp(logH(z))
    }

    func logPDF(_ x: Double) throws -> Double {
        if x == 0 { return -.infinity }
        return try logStandardDensity((log(x) - logMean) / logSD) - log(x) - log(logSD)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        try PositiveMath.hazardTails(logH((log(x) - logMean) / logSD))
    }

    func inverse(_ t: PositiveTarget) throws -> Double {
        let normal = try PositiveMath.hazardTails(log(-t.logUpper) - log(power))
        let p = min(normal.lower, normal.upper)
        if p < Double.leastNormalMagnitude { return try bisect(t) }
        let z = try ContinuousDistribution.normal().quantile(p, upperTail: normal.upper < normal.lower)
        return exp(logMean.addingProduct(logSD, z))
    }

    /// w = z √min(power, 1)，小 power 時右尾仍有固定量級的寬度。
    private var factor: Double { sqrt(min(power, 1)) }

    private func peak(_ k: Double) throws -> Double {
        let t = k * (logSD / factor)
        guard t.isFinite else { throw ProbabilityError.numerical("冪次對數常態動差") }
        var low = -50.0, high = 4 + t
        for _ in 0..<80 {
            let w = 0.5 * (low + high), z = w / factor
            let slope: Double
            if z >= 5 && power < 1 {
                // 1/R(z) − z 以連分數的第二層求得，保留小 power 下的一階項。
                var remainder = 0.0
                for j in (2...48).reversed() { remainder = 1 / (z + Double(j) * remainder) }
                slope = t - w + (1 - power) * remainder / factor
            } else {
                let mills = try PositiveMath.logMills(z)
                let correction = power > 1 ? -exp(log(power - 1) - mills) : (1 - power) * exp(-mills)
                slope = t + (correction - z) / factor
            }
            if slope > 0 { low = w } else { high = w }
        }
        return 0.5 * (low + high)
    }

    func moments() throws -> DistributionMoments {
        let t = logSD / factor
        func density(_ w: Double) throws -> Double {
            let z = w / factor
            if z < 5 { return try logStandardDensity(z) - log(factor) }
            // 在 w 尺度合併 log power 與 log z，power 很小時不先組成巨大平方。
            var r = 0.0
            for j in (2...48).reversed() { r = 1 / (z + Double(j) * r) }
            let ratio = -log1p(r / z)             // log(z R(z))
            let a = max(1, power)
            let tail = ratio - log(z) - ProbabilityMath.halfLogTwoPi
            return log(a) + log(w) - ratio - 0.5 * a * w * w + power * tail
        }
        if t < 0.05 {
            let m = try peak(0)
            func centered(_ square: Bool) throws -> Double {
                func integrand(_ w: Double) throws -> Double {
                    let d = expm1(t * (w - m)) / t
                    return try exp(density(w)) * (square ? d * d : d)
                }
                let low = try PositiveQuadrature.integrate(m - 12, min(m, 0), integrand)
                let middle = try PositiveQuadrature.integrate(max(m - 12, min(m, 0)), min(m + 12, max(m, 0)), integrand)
                let high = try PositiveQuadrature.integrate(max(m, 0), m + 12, integrand)
                return low + middle + high
            }
            let d = try centered(false), v = try centered(true) - d * d
            let center = logMean + t * m
            return try PositiveMath.fromLogMoments(center + log1p(t * d), 2 * (center + log(t)) + log(v))
        }
        func raw(_ k: Double) throws -> Double {
            try PositiveQuadrature.logIntegral(peak: peak(k), splitAt: 0) { try density($0) + k * t * $0 }
        }
        let m = try raw(1), s = try raw(2)
        return try PositiveMath.fromLogMoments(logMean + m, 2 * logMean + s + RandomMath.logComplement(2 * m - s))
    }
}
