import Foundation

/// 以位置和尺度指定多元常態與多元 t。共用 Cholesky 分解計算密度、觀測梯度及抽樣。
public struct EllipticalDistribution: Sendable {
    public let scale: [[Double]]
    public let degreesOfFreedom: Double?
    private let factor: EllipticalSampler
    private let constant: Double

    public var location: [Double] { factor.location }
    public var dimension: Int { factor.location.count }

    /// 尺度矩陣為 L Lᵀ。回傳方陣，上三角部分補零，供公式推導共用同一分解。
    public var choleskyFactor: [[Double]] {
        factor.lower.map { $0 + [Double](repeating: 0, count: dimension - $0.count) }
    }

    public static func normal(mean: [Double], covariance: [[Double]]) throws -> Self {
        try Self(location: mean, scale: covariance, degrees: nil)
    }

    public static func studentT(degreesOfFreedom n: Double, location: [Double],
                                scale: [[Double]]) throws -> Self {
        try ProbabilityMath.positive(n / 2)
        return try Self(location: location, scale: scale, degrees: n)
    }

    private init(location: [Double], scale: [[Double]], degrees: Double?) throws {
        let factor: EllipticalSampler
        do { factor = try EllipticalSampler(location: location, scale: scale) }
        catch { throw ProbabilityError.invalidParameter("位置維度、對稱性或尺度矩陣正定性") }
        self.factor = factor
        self.scale = scale
        degreesOfFreedom = degrees
        let root = compensatedSum(location.indices.lazy.map { log(factor.lower[$0][$0]) })
        let d = Double(location.count)
        if let n = degrees {
            let norm = DistributionFunctions.logBetaNormalizer(n/2, d/2) + DistributionFunctions.logGammaPositive(d/2)
            constant = norm - (d/2) * (log(n) + log(Double.pi)) - root
        } else {
            constant = -d * ProbabilityMath.halfLogTwoPi - root
        }
        guard constant.isFinite else { throw ProbabilityError.numerical("多元正規化常數") }
    }

    public var mean: [Double]? {
        if let n = degreesOfFreedom, n <= 1 { return nil }
        return location
    }

    public var covariance: [[Double]]? {
        guard let n = degreesOfFreedom else { return scale }
        if n <= 2 { return nil }
        let ratio = n / (n - 2)
        return scale.map { row in row.map { $0 * ratio } }
    }

    private func whiten(_ x: [Double]) throws -> [Double] {
        guard x.count == dimension, x.allSatisfy(\.isFinite) else {
            throw ProbabilityError.invalidObservation("多元觀測")
        }
        var z = x
        for i in x.indices {
            var u = x[i] - location[i]
            for j in 0..<i { u = u.addingProduct(-factor.lower[i][j], z[j]) }
            z[i] = u / factor.lower[i][i]
            guard z[i].isFinite else { throw ProbabilityError.numerical("白化座標") }
        }
        return z
    }

    public func mahalanobisSquared(_ x: [Double]) throws -> Double {
        let z = try whiten(x)
        return compensatedSum(z.lazy.map { $0 * $0 })
    }

    public func logDensity(at x: [Double]) throws -> Double {
        let norm = try whiten(x).reduce(0.0) { hypot($0,$1) }
        if let n = degreesOfFreedom {
            return constant - 0.5 * (n + Double(dimension)) * ProbabilityMath.softplus(2 * log(norm) - log(n))
        }
        return constant - 0.5 * norm * norm
    }

    public func density(at x: [Double]) throws -> Double { exp(try logDensity(at: x)) }

    /// 對觀測 x 的對數密度梯度。若求對位置參數的梯度，符號需反轉。
    public func score(at x: [Double]) throws -> [Double] {
        var s = try whiten(x)
        if let n = degreesOfFreedom {
            let length = s.reduce(0.0) { hypot($0,$1) }
            if length > sqrt(n) {
                let multiplier = (n + Double(dimension)) / (length + n / length)
                for i in s.indices { s[i] = -multiplier * (s[i] / length) }
            } else {
                let multiplier = (n + Double(dimension)) / (n + length * length)
                for i in s.indices { s[i] *= -multiplier }
            }
        } else { s = s.map(-) }
        for i in s.indices.reversed() {
            for j in (i+1)..<dimension { s[i] = s[i].addingProduct(-factor.lower[j][i], s[j]) }
            s[i] /= factor.lower[i][i]
        }
        guard s.allSatisfy(\.isFinite) else { throw ProbabilityError.numerical("多元對數密度梯度") }
        return s
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        if let n = degreesOfFreedom { return try factor.studentT(degreesOfFreedom: n, using: &rng) }
        return try factor.normal(using: &rng)
    }
}
