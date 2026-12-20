import Foundation

/// 對數值為常態加上非對稱 Laplace，後者依兩側權重抽取帶正負號的指數變數。
struct PositiveDoublePareto: PositiveKernel {
    let logMean, logSD, a, b: Double
    let scale: Double?

    var leftWeight: Double { -ProbabilityMath.softplus(ProbabilityMath.logRatio(b, a)) }
    var rightWeight: Double { -ProbabilityMath.softplus(ProbabilityMath.logRatio(a, b)) }

    /// 對單側的常態加指數變數，回傳 log(密度/率)、對數下尾、對數上尾。
    private func component(_ delta: Double, rate: Double) throws -> (Double, Double, Double) {
        let z = delta / logSD
        let c = rate * logSD, logC = log(rate) + log(logSD)
        let phi = -0.5 * z * z - ProbabilityMath.halfLogTwoPi
        let normal = try ProbabilityMath.normalTails(z)
        let term: Double
        if z <= c {
            term = c.isInfinite ? phi - logC : try phi + PositiveMath.logMills(c - z)
        } else {
            term = try (0.5 * c * c - rate * delta) + ProbabilityMath.normalTails(z - c).logLower
        }
        let lower: Double
        if z <= 1 {
            lower = try phi + PositiveMath.logMillsGap(-z, c - z, logWidth: logC)
        } else if rate * delta < 1e-6 {
            // 率趨近零時，在 E[1−exp(−c(z−Z)) ; Z<z] 保留前兩項。
            let ratio = exp(phi - normal.logLower) / z
            let first = 1 + ratio, second = first + 1 / z / z
            lower = log(rate) + log(delta) + normal.logLower + log(first - 0.5 * (rate * delta) * second)
        } else {
            lower = normal.logLower + RandomMath.logComplement(term - normal.logLower)
        }
        return (term, lower, ProbabilityMath.logAdd(normal.logUpper, term))
    }

    func logPDF(_ x: Double) throws -> Double {
        let constant = log(b) + leftWeight
        if x == 0 { return PositiveMath.atZero(b, finite: constant - logMean + 0.5 * logSD * logSD) }
        if let scale {
            let delta = ProbabilityMath.logRatio(x, scale)
            return constant - log(x) + (delta < 0 ? b : -a) * delta
        }
        let delta = log(x) - logMean
        let positive = try component(delta, rate: a).0
        let negative = try component(-delta, rate: b).0
        return constant + ProbabilityMath.logAdd(positive, negative) - log(x)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        if let scale {
            let delta = ProbabilityMath.logRatio(x, scale)
            return delta < 0 ? try .fromLog(leftWeight + b * delta) : try .fromLog(rightWeight - a * delta, upper: true)
        }
        let delta = log(x) - logMean
        let positive = try component(delta, rate: a)
        let negative = try component(-delta, rate: b)
        let lower = ProbabilityMath.logAdd(rightWeight + positive.1, leftWeight + negative.2)
        let upper = ProbabilityMath.logAdd(rightWeight + positive.2, leftWeight + negative.1)
        return try .fromLog(min(lower, upper), upper: upper < lower)
    }

    func inverse(_ t: PositiveTarget) throws -> Double {
        guard let scale else { return try bisect(t) }
        let delta = t.logLower < leftWeight ? (t.logLower - leftWeight) / b : (rightWeight - t.logUpper) / a
        return PositiveMath.scaled(scale, delta)
    }

    func moments() throws -> DistributionMoments {
        if a <= 1 { return try .init(nil, nil) }
        let mu = logMean + 0.5 * logSD * logSD - log1p(-1 / a) - ProbabilityMath.softplus(-log(b))
        if a <= 2 { return try .init(exp(mu), nil) }
        let right = PositiveMath.logSoftplus(-log(a) - log(a - 2))
        let left = PositiveMath.logSoftplus(-log(b) - log(b + 2))
        let delta = ProbabilityMath.logAdd(2 * log(logSD), ProbabilityMath.logAdd(right, left))
        return try PositiveMath.fromLogMoments(mu, 2 * mu + PositiveMath.logExpm1Exp(delta))
    }

    func draw(_ rng: inout SimulationRNG) -> Double {
        let base = logSD == 0 ? logMean : logMean.addingProduct(logSD, rng.standardNormal())
        let rate = log(rng.uniform()) < leftWeight ? -b : a
        let delta = -log(rng.uniform()) / rate
        if let scale { return PositiveMath.scaled(scale, delta) }
        return exp(base + delta)
    }
}
