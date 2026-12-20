import Foundation

/// 正定矩陣的 Wishart 與逆 Wishart 分配。密度相對於含對角的下三角元素。
public struct WishartDistribution: MatrixLaw {
    public let scale: [[Double]]
    public let degreesOfFreedom: Double
    public let isInverse: Bool
    public var dimension: Int { scale.count }
    private let factor: TriangularFactor
    private var lastDegrees: Double { degreesOfFreedom - Double(dimension - 1) }

    public static func wishart(degreesOfFreedom n: Double, scale: [[Double]]) throws -> Self {
        try Self(degrees: n, scale: scale, inverse: false)
    }

    /// 若 X 為逆 Wishart(ν,V)，則 X⁻¹ 為 Wishart(ν,V⁻¹)。
    public static func inverseWishart(degreesOfFreedom n: Double, scale: [[Double]]) throws -> Self {
        try Self(degrees: n, scale: scale, inverse: true)
    }

    private init(degrees n: Double, scale: [[Double]], inverse: Bool) throws {
        try ProbabilityMath.positive((n - Double(scale.count - 1)) / 2)
        factor = try TriangularFactor(positiveDefinite: scale)
        self.scale = scale
        degreesOfFreedom = n
        isInverse = inverse
    }

    public var mean: [[Double]]? {
        if isInverse && lastDegrees <= 2 { return nil }
        let multiplier = isInverse ? 1 / (lastDegrees - 2) : degreesOfFreedom
        return scale.map { row in row.map { multiplier * $0 } }
    }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double? {
        try VectorMath.check(first, second, rows: dimension, columns: dimension)
        let (i,j) = first, (k,l) = second
        if isInverse {
            guard lastDegrees > 4 else { return nil }
            let u = lastDegrees - 2
            let a = (scale[i][j] / u) * (scale[k][l] / u)
            let b = (scale[i][k] / u) * (scale[j][l] / u) + (scale[i][l] / u) * (scale[j][k] / u)
            return try VectorMath.finite((2 * a / (u + 1) + b * (u / (u + 1))) / (u - 2))
        }
        let cross = scale[i][k] * scale[j][l] + scale[i][l] * scale[j][k]
        return try VectorMath.finite(degreesOfFreedom * cross)
    }

    public func logDensity(at x: [[Double]]) throws -> Double {
        try VectorMath.check(x, rows: dimension, columns: dimension)
        guard let observed = try? TriangularFactor(positiveDefinite: x) else { return -.infinity }
        let base = isInverse ? observed : factor
        let t = try base.solve(isInverse ? factor.lower : observed.lower)
        // 白化後各對角為卡方平方根。連同 T → TTᵀ 的雅可比計算，避免大自由度時相消。
        var sum = CompensatedSum(-Double(dimension + 1) * base.logDeterminant)
        if isInverse {
            sum.add(Double(dimension + 1) * (factor.logDeterminant - observed.logDeterminant))
        }
        for i in t.indices {
            let a = (degreesOfFreedom - Double(i)) / 2
            let u = t[i][i]
            guard u > 0 else { throw ProbabilityError.numerical("Wishart 白化座標") }
            let front = ProbabilityMath.gammaFront(a, z: 0.5 * u * u, logZ: 2 * log(u) - log(2.0))
            if front == -.infinity { return -.infinity }
            sum.add(front - Double(dimension + 1 - i) * log(u))
            for j in 0..<i {
                let loss = 0.5 * t[i][j] * t[i][j]
                if loss.isInfinite { return -.infinity }
                sum.add(-loss - ProbabilityMath.halfLogTwoPi)
            }
        }
        return try VectorMath.logValue(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [[Double]] {
        let a = try TriangularFactor(bartlett: dimension, lastDegrees: lastDegrees, using: &rng)
        // 逆 Wishart 直接解 A Y = Lᵀ，再取 YᵀY。
        let y = isInverse ? try VectorMath.transpose(a.solve(VectorMath.transpose(factor.lower)))
                          : try factor.multiply(a.lower)
        return try VectorMath.checkedSample(VectorMath.gram(y))
    }
}
