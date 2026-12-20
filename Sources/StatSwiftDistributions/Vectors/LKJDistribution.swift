import Foundation

/// LKJ 相關矩陣分配。密度相對於嚴格下三角的 p(p−1)/2 個自由元素。
public struct LKJDistribution: MatrixLaw {
    public let dimension: Int
    public let shape: Double
    private let constant: Double

    public init(dimension p: Int, shape eta: Double) throws {
        guard (2...4096).contains(p) else { throw ProbabilityError.invalidParameter("相關矩陣階數") }
        try ProbabilityMath.positive(eta)
        dimension = p
        shape = eta
        var norm = CompensatedSum()
        for i in 1..<p {
            let a = Double(i) / 2, b = eta + Double(p - i - 1) / 2
            norm.add(VectorMath.gammaIncrement(b, by: a) - a * log(Double.pi))
        }
        constant = try VectorMath.finite(norm.value)
    }

    public var mean: [[Double]]? { VectorMath.diagonal(dimension) }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double? {
        try VectorMath.check(first, second, rows: dimension, columns: dimension)
        let (i,j) = first, (k,l) = second
        if i == j || !(first == second || (i == l && j == k)) { return 0 }
        return 0.5 / (shape + Double(dimension - 1) / 2)
    }

    public func logDensity(at x: [[Double]]) throws -> Double {
        try VectorMath.check(x, rows: dimension, columns: dimension)
        guard x.indices.allSatisfy({ x[$0][$0] == 1 }),
              let l = try? TriangularFactor(positiveDefinite: x) else { return -.infinity }
        return try VectorMath.logValue(constant + (shape - 1) * (2 * l.logDeterminant))
    }

    /// Cholesky 因子的對角由每列長度為 1 決定，此密度已包含變數變換的雅可比。
    public func logDensityOfCholeskyFactor(at l: [[Double]]) throws -> Double {
        try VectorMath.check(l, rows: dimension, columns: dimension)
        var value = CompensatedSum(constant)
        for i in l.indices {
            guard l[i][i] > 0, l[i].dropFirst(i+1).allSatisfy({ $0 == 0 }),
                  abs(VectorMath.dot(l[i],l[i]) - 1) <= 1e-12 else { return -.infinity }
            let power = shape - 1 + Double(dimension - i - 1) / 2
            value.add(power * (2 * log(l[i][i])))
        }
        return try VectorMath.logValue(value.value)
    }

    /// 各列先抽 i 個標準常態與一個獨立卡方平方根，再標準化長度。
    public func sampleCholeskyFactor(using rng: inout SimulationRNG) throws -> [[Double]] {
        var l = VectorMath.diagonal(dimension)
        for i in 1..<dimension {
            let b = shape + Double(dimension - i - 1) / 2
            let diagonal = try 0.5 * (rng.logUnitGamma(b) + log(2.0))
            l[i][i] = try RandomMath.positive(exp(diagonal))
            var length = l[i][i]
            for j in 0..<i {
                l[i][j] = rng.standardNormal()
                length = hypot(length, l[i][j])
            }
            for j in 0...i { l[i][j] /= length }
            guard l[i][i] > 0 else { throw ProbabilityError.numerical("LKJ 三角因子") }
        }
        return l
    }

    public func sample(using rng: inout SimulationRNG) throws -> [[Double]] {
        var r = try VectorMath.gram(sampleCholeskyFactor(using: &rng))
        for i in r.indices { r[i][i] = 1 }
        return try VectorMath.checkedSample(r)
    }
}
