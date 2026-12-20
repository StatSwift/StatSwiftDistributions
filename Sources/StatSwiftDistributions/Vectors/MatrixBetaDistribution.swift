import Foundation

/// 對稱正定矩陣的第一類及第二類貝他分配，α、β 皆須大於 (p−1)/2。
public struct MatrixBetaDistribution: MatrixLaw {
    public let dimension: Int
    public let alpha: Double
    public let beta: Double
    public let isTypeII: Bool
    private let adjustment: Double
    private var half: Double { Double(dimension + 1) / 2 }

    /// 0 < X < I 表示 X 與 I−X 皆正定。
    public static func typeI(dimension p: Int, alpha: Double, beta: Double) throws -> Self {
        try Self(p: p, a: alpha, b: beta, typeII: false)
    }

    /// 矩陣貝他第二類以 X > 0 為支撐集。
    public static func typeII(dimension p: Int, alpha: Double, beta: Double) throws -> Self {
        try Self(p: p, a: alpha, b: beta, typeII: true)
    }

    private init(p: Int, a: Double, b: Double, typeII: Bool) throws {
        guard (1...4096).contains(p) else { throw ProbabilityError.invalidParameter("矩陣階數") }
        let limit = Double(p - 1) / 2
        try ProbabilityMath.positive(a - limit, b - limit, a + b, 2 * a, 2 * b)
        dimension = p
        alpha = a
        beta = b
        isTypeII = typeII
        var c = CompensatedSum(-0.25 * Double(p * (p-1)) * log(Double.pi))
        for i in 1..<p {
            let offset = Double(i) / 2
            c.add(VectorMath.gammaIncrement(a + b - Double(i), by: offset))
        }
        adjustment = try VectorMath.finite(c.value)
    }

    public var mean: [[Double]]? {
        if isTypeII && beta <= half { return nil }
        let diagonal = isTypeII ? alpha / (beta - half) : alpha / (alpha + beta)
        return VectorMath.diagonal(dimension, diagonal)
    }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double? {
        try VectorMath.check(first, second, rows: dimension, columns: dimension)
        let (i,j) = first, (k,l) = second
        // 正交不變性使共變異數只有兩個係數。
        let cross = (i == k && j == l ? 1.0 : 0) + (i == l && j == k ? 1.0 : 0)
        let bothDiagonal = i == j && k == l
        if isTypeII {
            let u = 2 * (beta - half)
            guard u > 2 else { return nil }
            let d = (2 * alpha / u) * ((2 * alpha + u) / (u + 1)) / (u - 2)
            return try VectorMath.finite(d * (cross + (bothDiagonal ? 2 / u : 0)))
        }
        let s = alpha + beta
        let variance = (alpha / s) * (beta / s) / (s + 1)
        if dimension == 1 { return variance }
        return variance * ((s * cross - (bothDiagonal ? 1 : 0)) / (2 * s - 1))
    }

    private func secondMatrix(_ x: [[Double]]) -> [[Double]] {
        var y = x
        for i in y.indices {
            if !isTypeII {
                for j in y.indices { y[i][j] = -y[i][j] }
            }
            y[i][i] += 1
        }
        return y
    }

    public func logDensity(at x: [[Double]]) throws -> Double {
        try VectorMath.check(x, rows: dimension, columns: dimension)
        guard let a = try? TriangularFactor(positiveDefinite: x),
              let b = try? TriangularFactor(positiveDefinite: secondMatrix(x)) else { return -.infinity }
        // 每一階把正規化常數與對角樞紐合併為貝他密度。兩樞紐的和接近 1 時，
        // 直接由嚴格下三角元素算出差值，避免捨入誤差乘上巨大的形狀參數。
        var value = CompensatedSum(adjustment)
        for i in x.indices {
            let offset = Double(i) / 2, u = alpha - offset, v = beta - offset
            let lx = 2 * log(a.lower[i][i]), ly = 2 * log(b.lower[i][i])
            let ratio = isTypeII ? lx : lx - ly
            let lp = -ProbabilityMath.softplus(-ratio), lq = -ProbabilityMath.softplus(ratio)
            let front = ProbabilityMath.betaFront(u,v,logX: lp,logY: lq)
            if front == -.infinity { return -.infinity }
            value.add(front)
            var loss = CompensatedSum()
            for j in 0..<i {
                loss.add(a.lower[i][j] * a.lower[i][j])
                let square = b.lower[i][j] * b.lower[i][j]
                loss.add(isTypeII ? -square : square)
            }
            if isTypeII {
                let fraction = loss.value / b.lower[i][i] / b.lower[i][i]
                let logRatio = fraction < 0.5 ? log1p(-fraction) : ProbabilityMath.softplus(lx) - ly
                value.add((u + v) * logRatio)
                value.add((offset - half) * lx - Double(i) * ly)
            } else {
                let logSum = loss.value < 0.5 ? log1p(-loss.value) : ProbabilityMath.logAdd(lx,ly)
                value.add((u + v) * logSum)
                value.add((offset - half) * (lx + ly))
            }
        }
        return try VectorMath.logValue(value.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [[Double]] {
        let k = Double(dimension - 1)
        let a = try TriangularFactor(bartlett: dimension, lastDegrees: 2 * alpha - k, using: &rng)
        let b = try TriangularFactor(bartlett: dimension, lastDegrees: 2 * beta - k, using: &rng)
        let divisor: TriangularFactor
        if isTypeII {
            divisor = b
        } else {
            let total = VectorMath.gram(a.lower.indices.map { a.lower[$0] + b.lower[$0] })
            guard let factor = try? TriangularFactor(positiveDefinite: total) else {
                throw ProbabilityError.numerical("矩陣貝他分母")
            }
            divisor = factor
        }
        let x = try VectorMath.checkedSample(VectorMath.gram(divisor.solve(a.lower)))
        if !isTypeII { _ = try VectorMath.checkedSample(secondMatrix(x)) }
        return x
    }
}
