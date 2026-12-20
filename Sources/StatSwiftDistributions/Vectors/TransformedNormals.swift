import Foundation

/// 將多元常態的各座標取指數，密度以正象限的勒貝格測度為準。
public struct MultivariateLogNormalDistribution: VectorLaw {
    public let logMean: [Double]
    public let logCovariance: [[Double]]
    private let normal: EllipticalDistribution

    public init(logMean: [Double], logCovariance: [[Double]]) throws {
        normal = try .normal(mean: logMean, covariance: logCovariance)
        self.logMean = logMean
        self.logCovariance = logCovariance
    }

    private var logExpectation: [Double] {
        logMean.indices.map { logMean[$0] + 0.5 * logCovariance[$0][$0] }
    }

    public var mean: [Double] { logExpectation.map { exp($0) } }

    public var covariance: [[Double]] {
        let u = logExpectation
        return u.indices.map { i in
            u.indices.map { j in
                let c = logCovariance[i][j]
                if c == 0 { return 0 }
                let delta = c > 1 ? c + log1p(-exp(-c)) : log(abs(expm1(c)))
                return (c < 0 ? -1.0 : 1.0) * exp(u[i] + u[j] + delta)
            }
        }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: logMean.count)
        guard x.allSatisfy({ $0 > 0 }) else { return -.infinity }
        let z = x.map { log($0) }
        return try VectorMath.logValue(normal.logDensity(at: z) - compensatedSum(z))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        try normal.sample(using: &rng).map { try RandomMath.positive(exp($0)) }
    }
}

/// 以最後一類為基準，log(Xᵢ / Xₖ) 服從指定的多元常態。
public struct LogisticNormalDistribution: VectorLaw {
    public let logRatioMean: [Double]
    public let logRatioCovariance: [[Double]]
    public var dimension: Int { logRatioMean.count + 1 }
    private let normal: EllipticalDistribution

    public init(logRatioMean: [Double], logRatioCovariance: [[Double]]) throws {
        normal = try .normal(mean: logRatioMean, covariance: logRatioCovariance)
        self.logRatioMean = logRatioMean
        self.logRatioCovariance = logRatioCovariance
    }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: dimension)
        guard x.allSatisfy({ $0 > 0 && $0 <= 1 }), abs(compensatedSum(x) - 1) <= 1e-12 else {
            return -.infinity
        }
        let z = x.dropLast().map { ProbabilityMath.logRatio($0, x[dimension - 1]) }
        let jacobian = compensatedSum(x.lazy.map { log($0) })
        return try VectorMath.logValue(normal.logDensity(at: z) - jacobian)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let z = try normal.sample(using: &rng) + [0.0]
        let largest = z.max() ?? 0
        let scaled = z.map { exp($0 - largest) }, total = compensatedSum(scaled)
        return try scaled.map { try RandomMath.positive($0 / total) }
    }
}
