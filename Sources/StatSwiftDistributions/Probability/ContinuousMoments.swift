import Foundation

extension ContinuousDistribution {
    public func moments() throws -> DistributionMoments {
        try validate()
        switch self {
        case .normal(let m, let s): return try .init(m, s * s)
        case .uniform(let a,let b):
            let width = b - a
            return try .init(a / 2 + b / 2, (width / 12) * width)
        case .gamma(let a,let b): return try .init(a / b, (a / b) / b)
        case .beta(let a,let b):
            let m = a >= b ? 1 / (1 + b / a) : (a / b) / (1 + a / b)
            let complement = a >= b ? (b / a) / (1 + b / a) : 1 / (1 + a / b)
            return try .init(m, m * complement / (1 + a + b))
        case .studentT(let n,let m,let s):
            return try .init(n > 1 ? m : nil, n > 2 ? n / (n - 2) * s * s : nil)
        case .fisherF(let n,let d):
            let mean = d / (d - 2)
            let variance = 2 * mean * mean * (1 + (d - 2) / n) / (d - 4)
            return try .init(d > 2 ? mean : nil, d > 4 ? variance : nil)
        case .inverseGamma(let a,let b):
            let mean = b / (a - 1)
            return try .init(a > 1 ? mean : nil, a > 2 ? mean / (a - 2) * mean : nil)
        case .chiSquare(let n,let nc): return try .init(n + nc, 2 * n + 4 * nc)
        case .pareto(let m,let a):
            let mean = m * (a / (a - 1))
            return try .init(a > 1 ? mean : nil, a > 2 ? (mean / a) * (mean / (a - 2)) : nil)
        case .exponential(let r): return try .init(1 / r, 1 / r / r)
        case .weibull(let a,let s):
            let t = 1 / a, first = ProbabilityMath.logGammaOnePlus(t)
            let mean = exp(log(s) + first)
            let delta: Double
            if t < 1e-5 {
                delta = t * t * (.pi * .pi / 6 - 2.4041138063191885 * t + 3.788131317988983 * t * t)
            } else { delta = ProbabilityMath.logGammaOnePlus(2*t) - 2 * first }
            return try .init(mean, (expm1(delta) * mean) * mean)
        case .logNormal(let m,let s):
            let mean = exp(m + 0.5 * s * s)
            let variance = expm1(s * s)
            return try .init(mean, (variance * mean) * mean)
        case .logistic(let m,let s): return try .init(m, Double.pi * .pi / 3 * s * s)
        case .cauchy: return try .init(nil,nil)
        case .laplace(let m,let s): return try .init(m, 2 * s * s)
        }
    }
}
