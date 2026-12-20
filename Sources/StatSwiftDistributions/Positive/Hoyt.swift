import Foundation

/// X = √(Ω/(1+q²)) hypot(Z₁,qZ₂)，兩個 Z 獨立且為標準常態。
/// 固定極角 θ 後，Y = X²(1+q²)/(2Ω) 的條件平均為 cos²θ + q² sin²θ，服從指數分配。
struct PositiveHoyt: PositiveKernel {
    let q, omega: Double
    private var logQ2: Double { 2 * log(q) }
    private var logGap: Double { log1p(-q) + log1p(q) }

    private func logY(_ x: Double) -> Double {
        2 * ProbabilityMath.logRatio(x, sqrt(omega)) + log1p(q * q) - PositiveMath.logTwo
    }

    private func angular(_ integrand: (Double, Double) -> Double) throws -> Double {
        try PositiveQuadrature.integrate(0, 1) { u in
            let angle = 0.5 * Double.pi * u
            let s = sin(angle), c = cos(angle)
            return integrand(s * s, c * c)
        }
    }

    func logPDF(_ x: Double) throws -> Double {
        if x == 0 {
            return q == 0 ? 0.5 * (log(2 / Double.pi) - log(omega)) : -.infinity
        }
        // 以 tan θ = tan φ / √(q² + y(1−q²)) 變換，消除 q 趨近零時的狹窄峰值。
        let l = logY(x), d = ProbabilityMath.logAdd(logQ2, l + logGap)
        let a = exp(logQ2 - d), b = exp(l + logGap - d)
        let factor = try angular { s, c in
            let denominator = c + a * s
            return exp(-b * s / denominator) / denominator
        }
        return PositiveMath.logTwo + l - log(x) - exp(l) - 0.5 * d + log(factor)
    }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        let l = logY(x), y = exp(l)
        if y < 0.5 {
            // tan(π/2−θ) = √(q²+y) tan φ。先提出 y/√(q²+y) 保留極小下尾。
            let d = ProbabilityMath.logAdd(logQ2, l)
            let a = exp(logQ2 - d), b = exp(l - d)
            let factor = try angular { s, c in
                let f = b * c + y * s, g = a + b * s
                return f < 1e-16 * g ? 1 / g : -expm1(-f / g) / f
            }
            return try .fromLog(l - 0.5 * d + log(factor))
        }
        if !y.isFinite { return .above }
        // 大 y 先提出 exp(−y)，再把集中的極角拉回固定的積分區間。
        let d = ProbabilityMath.softplus(l + logGap), r = exp(-d), b = exp(l + logGap - d)
        let factor = try angular { s, c in
            exp(-b * s / (c + q * q * r * s)) / (c + r * s)
        }
        return try .fromLog(-y - 0.5 * d + log(factor), upper: true)
    }

    func moments() throws -> DistributionMoments {
        let angularMean = try angular { s, c in sqrt(c + q * q * s) }
        let m = sqrt(Double.pi / 2 / (1 + q * q)) * angularMean
        return try .init(sqrt(omega) * m, omega * (1 - m * m))
    }

    func draw(_ rng: inout SimulationRNG) -> Double {
        sqrt(omega) / sqrt(1 + q * q) * hypot(rng.standardNormal(), q * rng.standardNormal())
    }
}
