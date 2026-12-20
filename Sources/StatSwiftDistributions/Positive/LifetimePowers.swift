import Foundation

/// Chen 與冪次 Weibull 的單調變換。共同以 v = log E、E ~ Exp(1) 反解及積分。
struct PositiveLifetimePower: PositiveKernel {
    let shape, parameter, scale: Double
    let chen: Bool

    /// log(−log(1−exp(−exp(x))))，避免先求兩次接近 1 的補機率。
    private func logNegativeLog(_ x: Double) -> Double {
        if x < -36 { return log(-x) }
        if x > log(36.0) { return -exp(x) }
        return log(-PositiveMath.logOneMinusExpMinusExp(x))
    }

    private func basis(_ v: Double) -> Double {
        let u = v - log(parameter)
        return chen ? PositiveMath.logSoftplus(u) : logNegativeLog(u)
    }

    func logPDF(_ x: Double) -> Double {
        if x == 0 {
            if chen { return PositiveMath.atZero(shape, finite: log(parameter)) }
            return PositiveMath.atZero(shape * parameter, finite: -log(scale))
        }
        let z = shape * ProbabilityMath.logRatio(x, scale)
        let value = exp(z)
        if value == .infinity { return -.infinity }
        let factor = log(shape) + log(parameter) - log(x)
        if chen {
            let h = exp(log(parameter) + PositiveMath.logExpm1Exp(z))
            return factor + z + value - h
        }
        let lower = PositiveMath.logOneMinusExpMinusExp(z)
        return factor + (z - lower) - value + parameter * lower
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let z = shape * ProbabilityMath.logRatio(x, scale)
        if chen { return try PositiveMath.hazardTails(log(parameter) + PositiveMath.logExpm1Exp(z)) }
        return try PositiveMath.hazardTails(log(parameter) + logNegativeLog(z)).reversed
    }

    func inverse(_ target: PositiveTarget) -> Double {
        let v = log(-(chen ? target.logUpper : target.logLower))
        return PositiveMath.scaled(scale, basis(v) / shape)
    }

    /// 對數被積函數 v − exp(v) + k log(X/scale)。先找極大值，再積分相對於極大值的比。
    private func raw(_ k: Double) throws -> Double {
        let h = k / shape
        guard h.isFinite else { throw ProbabilityError.numerical("壽命分配動差階數") }
        var lo = chen ? 0 : min(0, log(parameter)) - max(50, 2 * h)
        var hi = chen ? log1p(h) : 0
        for _ in 0..<80 {
            let v = 0.5 * (lo + hi), t = v - log(parameter)
            let slope: Double
            if chen {
                slope = 1 - exp(v) + h * exp(-ProbabilityMath.softplus(-t) - PositiveMath.logSoftplus(t))
            } else {
                let logD: Double
                if t < -36 { logD = -log(-t) }
                else if t > log(36.0) { logD = t }
                else { logD = t - log(expm1(exp(t))) - logNegativeLog(t) }
                slope = 1 - exp(v) - h * exp(logD)
            }
            if slope > 0 { lo = v } else { hi = v }
        }
        let peak = 0.5 * (lo + hi)
        return try PositiveQuadrature.logIntegral(peak: peak) { v in v - exp(v) + h * basis(v) }
    }

    func moments() throws -> DistributionMoments {
        if !chen && parameter == 1 { return try PositivePower(1, power: shape, scale: scale).moments() }
        let center = basis(0)
        if shape >= 1_000, abs(center) < shape {
            // 以 v=0 為中心放大微小差異，避免兩個原點動差相減後變異數歸零。
            func centered(_ square: Bool) throws -> Double {
                try PositiveQuadrature.integrate(-64, 4.5) { v in
                    let z = shape * expm1((basis(v) - center) / shape)
                    return exp(v - exp(v)) * (square ? z * z : z)
                }
            }
            let m = try centered(false), v = try centered(true) - m * m
            let c = log(scale) + center / shape
            return try PositiveMath.fromLogMoments(c + log1p(m / shape), 2 * (c - log(shape)) + log(v))
        }
        let first = try raw(1), second = try raw(2)
        let logV = second + RandomMath.logComplement(2 * first - second)
        return try PositiveMath.fromLogMoments(first + log(scale), logV + 2 * log(scale))
    }
}

/// X^shape 是形狀 1 與 2、率 rate 的伽瑪混合，第二成分的權重為 1/(1+rate)。
struct PositiveLindley: PositiveKernel {
    let shape, rate: Double

    func logPDF(_ x: Double) -> Double {
        let constant = 2 * log(rate) - log1p(rate)
        if x == 0 { return PositiveMath.atZero(shape, finite: constant) }
        let z = shape * log(x), value = exp(log(rate) + z)
        if value == .infinity { return -.infinity }
        return constant + log(shape) + (shape - 1) * log(x) + ProbabilityMath.softplus(z) - value
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let q = log(rate) + shape * log(x) - log1p(rate)
        // H = rate × exp(q) + exp(q) − log(1+exp(q))。
        let remainder: Double
        if q < -36 { remainder = 2 * q - PositiveMath.logTwo }
        else if q > 42 { remainder = q }
        else { remainder = log(ProbabilityMath.logRemainder(exp(q))) }
        return try PositiveMath.hazardTails(ProbabilityMath.logAdd(log(rate) + q, remainder))
    }

    func moments() throws -> DistributionMoments {
        let h = 1 / shape, t = log(h) - log1p(rate)
        let m = ProbabilityMath.logGammaOnePlus(h) + ProbabilityMath.softplus(t) - h * log(rate)
        let curvature = PositiveMath.logGammaCurvature(1, h)
        let adjustment = PositiveMath.logSoftplus(2 * t - ProbabilityMath.softplus(PositiveMath.logTwo + t))
        let delta = curvature + RandomMath.logComplement(adjustment - curvature)
        return try PositiveMath.fromLogMoments(m, 2 * m + PositiveMath.logExpm1Exp(delta))
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        let k = rng.uniform() < 1 / (1 + rate) ? 2.0 : 1.0
        return try exp((rng.logUnitGamma(k) - log(rate)) / shape)
    }
}
