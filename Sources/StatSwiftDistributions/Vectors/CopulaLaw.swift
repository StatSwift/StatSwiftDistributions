import Foundation

/// 各邊際皆為 (0,1) 均勻分配的聯合機率模型。
public protocol CopulaLaw: VectorLaw {
    var dimension: Int { get }
}

extension CopulaLaw {
    public var mean: [Double] { [Double](repeating: 0.5, count: dimension) }
    public var marginalVariance: Double { 1.0 / 12 }

    /// 指定連續邊際，計算原觀測值的聯合對數密度。
    public func logDensity(at x: [Double], marginals: [any ContinuousLaw]) throws -> Double {
        guard marginals.count == dimension else { throw ProbabilityError.invalidParameter("邊際分配個數") }
        try VectorMath.check(x, count: dimension)
        var u = [Double](), value = CompensatedSum()
        for i in x.indices {
            let logPDF = try marginals[i].logDensity(at: x[i])
            if logPDF == -.infinity { return -.infinity }
            let tails = try marginals[i].tails(at: x[i])
            if tails.logLower == -.infinity || tails.logUpper == -.infinity { return -.infinity }
            u.append(try CopulaMath.interior(tails.lower))
            value.add(logPDF)
        }
        return try VectorMath.logValue(value.value + logDensity(at: u))
    }

    /// 先抽相依的均勻向量，再分別套用邊際分位數。
    public func sample(marginals: [any ContinuousLaw], using rng: inout SimulationRNG) throws -> [Double] {
        guard marginals.count == dimension else { throw ProbabilityError.invalidParameter("邊際分配個數") }
        let u = try sample(using: &rng)
        try VectorMath.check(u, count: dimension)
        return try u.indices.map { i in
            try VectorMath.finite(marginals[i].quantile(CopulaMath.interior(u[i])))
        }
    }
}

enum CopulaMath {
    static func interior(_ u: Double) throws -> Double {
        guard u > 0 && u < 1 else { throw ProbabilityError.numerical("均勻邊際捨入至端點") }
        return u
    }
}

/// 以相關矩陣指定高斯或 t 連接函數。
public struct EllipticalCopula: CopulaLaw {
    public let correlation: [[Double]]
    public var degreesOfFreedom: Double? { joint.degreesOfFreedom }
    public var dimension: Int { correlation.count }
    private let joint: EllipticalDistribution
    private let marginal: ContinuousDistribution

    public static func gaussian(correlation: [[Double]]) throws -> Self {
        try Self(correlation: correlation,degrees: nil)
    }

    public static func studentT(degreesOfFreedom n: Double, correlation: [[Double]]) throws -> Self {
        try Self(correlation: correlation,degrees: n)
    }

    private init(correlation r: [[Double]], degrees: Double?) throws {
        guard r.count >= 2, r.indices.allSatisfy({ r[$0].count == r.count && r[$0][$0] == 1 }) else {
            throw ProbabilityError.invalidParameter("相關矩陣")
        }
        let zero = [Double](repeating: 0, count: r.count)
        if let n = degrees {
            joint = try .studentT(degreesOfFreedom: n, location: zero, scale: r)
            marginal = .studentT(degreesOfFreedom: n)
        } else {
            joint = try .normal(mean: zero, covariance: r)
            marginal = .normal()
        }
        correlation = r
    }

    public var kendallsTau: [[Double]] { correlation.map { row in row.map { 2 * asin($0) / .pi } } }

    public func logDensity(at u: [Double]) throws -> Double {
        try VectorMath.check(u, count: dimension)
        guard u.allSatisfy({ $0 > 0 && $0 < 1 }) else { return -.infinity }
        let x = try u.map { try marginal.quantile($0) }
        return try VectorMath.logValue(joint.logDensity(at: x) - marginal.logLikelihood(x))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        try joint.sample(using: &rng).map { try CopulaMath.interior(marginal.cdf($0)) }
    }
}
