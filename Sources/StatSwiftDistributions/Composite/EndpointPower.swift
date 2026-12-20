import Foundation

/// 離有限端點距離 t 時，尾機率的首項 C tᵅ。用來判斷密度的 0 × ∞ 極限。
struct CompositeEndpointPower {
    let exponent: Double
    let logCoefficient: Double

    func logDensityLimit() throws -> Double {
        if exponent < 1 { return .infinity }
        if exponent > 1 { return -.infinity }
        guard exponent == 1, logCoefficient.isFinite else {
            throw ProbabilityError.numerical("端點密度極限")
        }
        return logCoefficient
    }

    static func of(_ law: any ContinuousLaw, lower: Bool) throws -> Self {
        let x = try law.quantile(lower ? 0 : 1)
        guard x.isFinite else { throw ProbabilityError.numerical("無界端點") }
        let logDensity = try law.logDensity(at: x)
        if logDensity.isFinite { return .init(exponent: 1, logCoefficient: logDensity) }
        // 密度趨零時尾機率為 o(t)，再乘其他尾機率仍是 o(t)。
        if logDensity == -.infinity { return .init(exponent: .infinity, logCoefficient: 0) }
        if let d = law as? AffineContinuous {
            let p = try of(d.base, lower: d.scale > 0 ? lower : !lower)
            return .init(exponent: p.exponent, logCoefficient: p.logCoefficient - p.exponent * log(abs(d.scale)))
        }
        if let d = law as? TruncatedContinuous, try x == d.base.quantile(lower ? 0 : 1) {
            let p = try of(d.base, lower: lower)
            return .init(exponent: p.exponent, logCoefficient: p.logCoefficient - d.logNormalization)
        }
        if let d = law as? ContinuousMixture {
            var power = Double.infinity, coefficient = -Double.infinity
            for i in d.weights.active where try x == d.components[i].quantile(lower ? 0 : 1) {
                let p = try of(d.components[i], lower: lower)
                if p.exponent < power { power = p.exponent; coefficient = -.infinity }
                if p.exponent == power {
                    coefficient = ProbabilityMath.logAdd(coefficient, d.logWeights[i] + p.logCoefficient)
                }
            }
            return .init(exponent: power, logCoefficient: coefficient)
        }
        if let d = law as? ContinuousDistribution {
            switch d {
            case .beta(let a, let b):
                let shape = lower ? a : b
                return .init(exponent: shape,
                             logCoefficient: DistributionFunctions.logBetaNormalizer(a, b) - log(shape))
            case .gamma(let a, let rate):
                return .init(exponent: a, logCoefficient: a * log(rate) - ProbabilityMath.logGammaOnePlus(a))
            case .weibull(let a, let scale):
                return .init(exponent: a, logCoefficient: -a * log(scale))
            case .chiSquare(let df, let ncp):
                let a = df / 2
                return .init(exponent: a,
                             logCoefficient: -ncp / 2 - a * log(2.0) - ProbabilityMath.logGammaOnePlus(a))
            case .fisherF(let numerator, let denominator):
                let a = numerator / 2, b = denominator / 2
                let c = DistributionFunctions.logBetaNormalizer(a, b) - log(a)
                return .init(exponent: a, logCoefficient: c + a * ProbabilityMath.logRatio(a, b))
            default: break
            }
        }
        throw ProbabilityError.numerical("無法判定端點密度極限")
    }
}
