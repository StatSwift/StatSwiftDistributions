import Foundation

/// 常用的一維分配。使用正規化密度，與模型評估時可省略常數的目標函數分開。
public enum ContinuousDistribution: Equatable, Sendable {
    case normal(mean: Double = 0, sd: Double = 1)
    case gamma(shape: Double, rate: Double)
    case beta(alpha: Double, beta: Double)
    case studentT(degreesOfFreedom: Double, location: Double = 0, scale: Double = 1)
    case fisherF(numerator: Double, denominator: Double)
    case inverseGamma(shape: Double, scale: Double)
    case chiSquare(degreesOfFreedom: Double, noncentrality: Double = 0)
    case pareto(minimum: Double, shape: Double)
    case uniform(lower: Double = 0, upper: Double = 1)
    case exponential(rate: Double)
    case weibull(shape: Double, scale: Double)
    case logNormal(logMean: Double = 0, logSD: Double = 1)
    case logistic(location: Double = 0, scale: Double = 1)
    case cauchy(location: Double = 0, scale: Double = 1)
    case laplace(location: Double = 0, scale: Double = 1)

    func validate() throws {
        switch self {
        case .studentT(let df, let m, let s):
            try ProbabilityMath.positive(df / 2, s)
            guard m.isFinite else { throw ProbabilityError.invalidParameter("位置") }
        case .normal(let m, let s), .logNormal(let m, let s), .logistic(let m, let s),
             .cauchy(let m, let s), .laplace(let m, let s):
            try ProbabilityMath.positive(s)
            guard m.isFinite else { throw ProbabilityError.invalidParameter("位置") }
        case .gamma(let a, let b), .inverseGamma(let a, let b), .beta(let a, let b),
             .pareto(let a, let b), .weibull(let a, let b):
            try ProbabilityMath.positive(a, b)
        case .exponential(let rate):
            try ProbabilityMath.positive(rate)
        case .fisherF(let a, let b):
            try ProbabilityMath.positive(a / 2, b / 2)
        case .chiSquare(let df, let ncp):
            try ProbabilityMath.positive(df / 2)
            guard ncp.isFinite, ncp >= 0 else { throw ProbabilityError.invalidParameter("非中央參數") }
        case .uniform(let l, let r):
            guard r > l, (r - l).isFinite else { throw ProbabilityError.invalidParameter("均勻區間") }
        }
    }

    var support: (Double,Double) {
        switch self {
        case .normal, .studentT, .logistic, .laplace, .cauchy: return (-.infinity, .infinity)
        case .uniform(let a,let b): return (a,b)
        case .beta: return (0,1)
        case .pareto(let a,_): return (a,.infinity)
        default: return (0,.infinity)
        }
    }

    /// 密度端點採從支撐集內側取得的單側極限。支撐集外傳回負無窮。
    public func logDensity(at x: Double) throws -> Double {
        try validate()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        guard x.isFinite, x >= support.0, x <= support.1 else { return -.infinity }
        let value = try logPDF(x)
        guard !value.isNaN, value != .infinity || x == support.0 || x == support.1 else {
            throw ProbabilityError.numerical("連續對數密度")
        }
        return value
    }

    public func density(at x: Double) throws -> Double {
        exp(try logDensity(at: x))
    }

    func standardized(_ x: Double, _ m: Double, _ s: Double) -> Double {
        let d = x - m
        return d.isFinite ? d / s : x / s - m / s
    }

    private func logPDF(_ x: Double) throws -> Double {
        typealias M = ProbabilityMath
        func zero(_ shape: Double, atOne: Double) -> Double {
            if shape == 1 { return atOne }
            return shape < 1 ? .infinity : -.infinity
        }
        switch self {
        case .normal(let m, let s), .logNormal(let m, let s):
            var y = x, change = 0.0
            if case .logNormal = self {
                if x == 0 { return -.infinity }
                y = log(x); change = -y
            }
            let z = standardized(y, m, s)
            return -M.halfLogTwoPi - log(s) - 0.5 * z * z + change
        case .gamma(let a, let rate):
            if x == 0 { return zero(a, atOne: log(rate)) }
            if a == 1 { return log(rate) - rate * x }
            return M.gammaFront(a, z: x * rate, logZ: log(x) + log(rate)) - log(x)
        case .inverseGamma(let a, let b):
            if x == 0 { return -.infinity }
            return M.gammaFront(a, z: b / x, logZ: M.logRatio(b,x)) - log(x)
        case .beta(let a, let b):
            if x == 0 { return zero(a, atOne: log(b)) }
            if x == 1 { return zero(b, atOne: log(a)) }
            let lx = log(x), ly = log1p(-x)
            if min(a,b) < 10 { return DistributionFunctions.logBetaNormalizer(a,b) + (a - 1) * lx + (b - 1) * ly }
            return M.betaFront(a,b,logX: lx,logY: ly) - lx - ly
        case .studentT(let n, let m, let s):
            let z = standardized(x,m,s)
            let ratio = M.softplus(2 * log(abs(z)) - log(n))
            return DistributionFunctions.logBetaNormalizer(n/2, 0.5) - log(s) - 0.5 * log(n) - (0.5 * n + 0.5) * ratio
        case .fisherF(let n, let d):
            if x == 0 { return zero(n/2, atOne: 0) }
            let logOdds = log(x) + M.logRatio(n,d)
            return M.betaFront(n/2, d/2, logX: -M.softplus(-logOdds), logY: -M.softplus(logOdds)) - log(x)
        case .chiSquare(let n, let nc):
            if x == 0 { return zero(n/2, atOne: -log(2.0) - nc/2) }
            return try M.chiSquare(x, n, nc, density: true).0
        case .pareto(let m, let a):
            return log(a) - log(x) - a * M.logRatio(x,m)
        case .uniform(let a, let b):
            return -log(b - a)
        case .exponential(let r):
            return log(r) - r * x
        case .weibull(let a, let s):
            if x == 0 { return zero(a, atOne: -log(s)) }
            let z = M.logRatio(x,s), power = exp(a * z)
            if power == .infinity { return -.infinity }
            return log(a) - log(s) + (a - 1) * z - power
        case .cauchy(let m, let s):
            return -log(Double.pi) - log(s) - M.softplus(2 * log(abs(standardized(x,m,s))))
        case .laplace(let m, let s):
            return -log(2.0) - log(s) - abs(standardized(x,m,s))
        case .logistic(let m, let s):
            let z = abs(standardized(x,m,s))
            return -log(s) - z - 2 * log1p(exp(-z))
        }
    }
}
