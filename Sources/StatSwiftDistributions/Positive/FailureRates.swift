import Foundation

/// 三種非遞減危險率模型，共用生存函數積分求動差。
enum PositiveFailureRate: PositiveKernel {
    case gompertz(Double, Double, Double)
    case linear(Double, Double)
    case saturating(Double, Double, Double)

    /// 回傳 log h(x)、log H(x)，其中 H(x) 是危險率從 0 到 x 的積分。
    private func hazards(_ x: Double) -> (Double, Double) {
        let lx = log(x)
        switch self {
        case .gompertz(let r, let g, let c):
            if r == 0 { return (log(c), log(c) + lx) }
            let z = g * x
            let instant = ProbabilityMath.logAdd(log(c), log(r) + z)
            let logRatio: Double
            if z == 0 { logRatio = 0 }
            else if z > 36 { logRatio = z - log(g) - lx }
            else { logRatio = log(expm1(z) / z) }
            return (instant, lx + ProbabilityMath.logAdd(log(c), log(r) + logRatio))
        case .linear(let r, let slope):
            let term = log(slope) + lx
            return (ProbabilityMath.logAdd(log(r), term), lx + ProbabilityMath.logAdd(log(r), term - PositiveMath.logTwo))
        case .saturating(let r, let b, let c):
            let z = c * x, lz = log(c) + lx
            let instant = log(b) + PositiveMath.logOneMinusExpMinusExp(lz)
            let ratio: Double
            if z < 0.001 {
                // log(1 − (1−exp(−z))/z)，z 很小時用級數保留消失的一次項。
                let correction = -1.0 / 3 + z * (1.0 / 12 + z * (-1.0 / 60 + z / 360))
                ratio = lz - PositiveMath.logTwo + log1p(z * correction)
            } else {
                ratio = log1p(expm1(-z) / z)
            }
            return (ProbabilityMath.logAdd(log(r), instant), lx + ProbabilityMath.logAdd(log(r), log(b) + ratio))
        }
    }

    func logPDF(_ x: Double) -> Double {
        let (instant, cumulative) = hazards(x)
        if cumulative == .infinity { return -.infinity }
        return instant - exp(cumulative)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails { try PositiveMath.hazardTails(hazards(x).1) }

    func inverse(_ t: PositiveTarget) throws -> Double {
        let l = log(-t.logUpper)
        switch self {
        case .gompertz(let r, let g, let c):
            if r == 0 || g == 0 { return exp(l - ProbabilityMath.logAdd(log(r), log(c))) }
            if c > 0 { return try bisect(t) }
            return exp(PositiveMath.logSoftplus(log(g) + l - log(r)) - log(g))
        case .linear(let r, let slope):
            let logRoot = 0.5 * ProbabilityMath.logAdd(2 * log(r), PositiveMath.logTwo + log(slope) + l)
            return exp(PositiveMath.logTwo + l - ProbabilityMath.logAdd(log(r), logRoot))
        case .saturating(let r, let b, let c):
            if b == 0 || c == 0 { return exp(l - log(r)) }
            return try bisect(t)
        }
    }

    func moments() throws -> DistributionMoments {
        // 用 H(x)=1 的解作為時間單位。H 凸且 H(0)=0，超過 H=56 的生存積分可忽略。
        let unit = try checkedQuantile(exp(-1.0), upper: true)
        let last = try checkedQuantile(exp(-56.0), upper: true) / unit
        func survival(_ t: Double) throws -> Double { try probabilities(unit * t).upper }
        let m = try PositiveQuadrature.integrate(0, 1, survival) + PositiveQuadrature.integrate(1, last, survival)
        // 直接求 E[(X−m)²]，危險率成長很快時不必用兩個相近的數相減。
        let left = try PositiveQuadrature.integrate(0, m) { t in
            2 * (m - t) * (try probabilities(unit * t).lower)
        }
        let right = try PositiveQuadrature.integrate(m, last) { t in
            2 * (t - m) * (try survival(t))
        }
        return try .init(unit * m, (left + right) * unit * unit)
    }

    func draw(_ rng: inout SimulationRNG) throws -> Double {
        if case .gompertz(let r, let g, let c) = self, c > 0 && r > 0 {
            let age = try Self.gompertz(r, g, 0).inverse(PositiveTarget(rng.uniform(), upper: true))
            return min(age, -log(rng.uniform()) / c)
        }
        return try inverse(PositiveTarget(rng.uniform(), upper: true))
    }
}
