import Foundation

/// 矩形隨機矩陣的常態與 t 分配。尺度分為列、欄兩個正定矩陣。
public struct MatrixVariateDistribution: MatrixLaw {
    public let location: [[Double]]
    public let rowScale: [[Double]]
    public let columnScale: [[Double]]
    public let degreesOfFreedom: Double?
    public var rows: Int { rowScale.count }
    public var columns: Int { columnScale.count }
    private let row: TriangularFactor
    private let column: TriangularFactor
    private let constant: Double

    public static func normal(mean: [[Double]], rowCovariance: [[Double]],
                              columnCovariance: [[Double]]) throws -> Self {
        try Self(location: mean, rowScale: rowCovariance, columnScale: columnCovariance, degrees: nil)
    }

    /// 任一元素的邊際為自由度 ν、尺度 √(Rᵢᵢ Cⱼⱼ) 的 Student t。
    public static func studentT(degreesOfFreedom n: Double, location: [[Double]],
                                rowScale: [[Double]], columnScale: [[Double]]) throws -> Self {
        try ProbabilityMath.positive(n / 2)
        return try Self(location: location, rowScale: rowScale, columnScale: columnScale, degrees: n)
    }

    private init(location: [[Double]], rowScale: [[Double]], columnScale: [[Double]], degrees: Double?) throws {
        let p = rowScale.count, q = columnScale.count
        guard location.count == p, location.allSatisfy({ $0.count == q && $0.allSatisfy(\.isFinite) }) else {
            throw ProbabilityError.invalidParameter("位置矩陣")
        }
        row = try TriangularFactor(positiveDefinite: rowScale)
        column = try TriangularFactor(positiveDefinite: columnScale)
        self.location = location
        self.rowScale = rowScale
        self.columnScale = columnScale
        degreesOfFreedom = degrees
        var norm = CompensatedSum(-Double(q) * row.logDeterminant - Double(p) * column.logDeterminant)
        if let n = degrees {
            for i in 0..<min(p,q) {
                norm.add(VectorMath.gammaIncrement((n + Double(i)) / 2, by: Double(max(p,q)) / 2))
            }
            norm.add(-0.5 * Double(p) * Double(q) * (log(n) + log(Double.pi)))
        } else {
            norm.add(-Double(p) * Double(q) * ProbabilityMath.halfLogTwoPi)
        }
        constant = try VectorMath.finite(norm.value)
    }

    public var mean: [[Double]]? {
        if let n = degreesOfFreedom, n <= 1 { return nil }
        return location
    }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double? {
        try VectorMath.check(first, second, rows: rows, columns: columns)
        let product = rowScale[first.0][second.0] * columnScale[first.1][second.1]
        if let n = degreesOfFreedom {
            guard n > 2 else { return nil }
            return try VectorMath.finite(product * (n / (n - 2)))
        }
        return try VectorMath.finite(product)
    }

    public func logDensity(at x: [[Double]]) throws -> Double {
        try VectorMath.check(x, rows: rows, columns: columns)
        var delta = x
        for i in x.indices {
            for j in x[i].indices { delta[i][j] -= location[i][j] }
        }
        var z = try column.solve(VectorMath.transpose(row.solve(delta)))
        if let n = degreesOfFreedom {
            if rows < columns { z = VectorMath.transpose(z) }
            let root = sqrt(n)
            let logDet = try VectorMath.logIdentityPlusGram(z.map { r in r.map { $0 / root } })
            return try VectorMath.logValue(constant - 0.5 * (n + Double(rows + columns - 1)) * logDet)
        }
        let norm = z.joined().reduce(0.0) { hypot($0,$1) }
        return try VectorMath.logValue(constant - 0.5 * norm * norm)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [[Double]] {
        var z = location.map { r in r.map { _ in rng.standardNormal() } }
        if let n = degreesOfFreedom {
            // 小的一側抽 Wishart，條件於它時其餘各欄獨立。
            if rows > columns { z = VectorMath.transpose(z) }
            let a = try TriangularFactor(bartlett: z.count, lastDegrees: n, using: &rng)
            let root = sqrt(n)
            z = try a.solve(z, transposed: true).map { r in r.map { $0 * root } }
            if rows > columns { z = VectorMath.transpose(z) }
        }
        let standardized = try column.multiply(VectorMath.transpose(row.multiply(z)))
        var y = location
        for i in location.indices {
            for j in location[i].indices { y[i][j] = try VectorMath.finite(location[i][j] + standardized[j][i]) }
        }
        return y
    }
}
