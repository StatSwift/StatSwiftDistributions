import Foundation

enum SphereMath {
    static func logArea(_ d: Int) -> Double {
        let half = Double(d) / 2
        return log(2.0) + half * log(Double.pi) - DistributionFunctions.logGammaPositive(half)
    }

    static func length(_ x: [Double]) -> Double { x.reduce(0.0) { hypot($0,$1) } }

    static func onUnitSphere(_ x: [Double], _ d: Int) throws -> Bool {
        try VectorMath.check(x, count: d)
        return abs(length(x) - 1) <= 1e-12
    }

    static func normalize(_ x: [Double]) throws -> [Double] {
        let norm = length(x)
        guard norm > 0 && norm.isFinite else { throw ProbabilityError.numerical("方向向量標準化") }
        return x.map { $0 / norm }
    }

    static func direction(_ d: Int, using rng: inout SimulationRNG) throws -> [Double] {
        try normalize((0..<d).map { _ in rng.standardNormal() })
    }

    static func check(_ d: Int, _ radius: Double) throws {
        guard (1...4096).contains(d), radius.isNormal, radius > 0 else {
            throw ProbabilityError.invalidParameter("球的維度或半徑")
        }
    }
}

/// 半徑 r、圓心為原點的球面，密度相對於球面面積。
public struct UniformSphereDistribution: VectorLaw {
    public let dimension: Int
    public let radius: Double

    public init(dimension: Int, radius: Double = 1) throws {
        try SphereMath.check(dimension,radius)
        self.dimension = dimension
        self.radius = radius
    }

    public var mean: [Double] { [Double](repeating: 0, count: dimension) }
    public var covariance: [[Double]] { VectorMath.diagonal(dimension, radius / Double(dimension) * radius) }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: dimension)
        guard abs(SphereMath.length(x.map { $0 / radius }) - 1) <= 1e-12 else { return -.infinity }
        return -SphereMath.logArea(dimension) - Double(dimension - 1) * log(radius)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        try SphereMath.direction(dimension,using: &rng).map { $0 * radius }
    }
}

/// 半徑 r、圓心為原點的實心球，密度相對於體積。
public struct UniformBallDistribution: VectorLaw {
    public let dimension: Int
    public let radius: Double

    public init(dimension: Int, radius: Double = 1) throws {
        try SphereMath.check(dimension,radius)
        self.dimension = dimension
        self.radius = radius
    }

    public var mean: [Double] { [Double](repeating: 0, count: dimension) }
    public var covariance: [[Double]] { VectorMath.diagonal(dimension, radius / Double(dimension + 2) * radius) }

    public func logDensity(at x: [Double]) throws -> Double {
        try VectorMath.check(x, count: dimension)
        guard SphereMath.length(x) <= radius else { return -.infinity }
        return log(Double(dimension)) - SphereMath.logArea(dimension) - Double(dimension) * log(radius)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let r = radius * exp(log(rng.uniform()) / Double(dimension))
        return try SphereMath.direction(dimension,using: &rng).map { $0 * r }
    }
}

/// Stiefel 流形上的均勻分配。參考測度為各欄依序所在單位球面的面積乘積。
public struct UniformStiefelDistribution: MatrixLaw {
    public let rows: Int
    public let columns: Int
    private let constant: Double

    public init(rows: Int, columns: Int) throws {
        guard (1...4096).contains(rows), (1...rows).contains(columns) else {
            throw ProbabilityError.invalidParameter("正交標架的列數或欄數")
        }
        self.rows = rows
        self.columns = columns
        constant = -compensatedSum((0..<columns).lazy.map { SphereMath.logArea(rows - $0) })
    }

    public var mean: [[Double]]? { [[Double]](repeating: [Double](repeating: 0, count: columns), count: rows) }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double? {
        try VectorMath.check(first, second, rows: rows, columns: columns)
        return first == second ? 1 / Double(rows) : 0
    }

    public func logDensity(at x: [[Double]]) throws -> Double {
        try VectorMath.check(x, rows: rows, columns: columns)
        let y = VectorMath.transpose(x)
        for i in y.indices {
            for j in 0...i {
                let target = i == j ? 1.0 : 0
                guard abs(VectorMath.dot(y[i],y[j]) - target) <= 1e-12 else { return -.infinity }
            }
        }
        return constant
    }

    public func sample(using rng: inout SimulationRNG) throws -> [[Double]] {
        var basis = [[Double]]()
        for _ in 0..<columns {
            var y = (0..<rows).map { _ in rng.standardNormal() }
            // 再做一次正交化，減少接近線性相依時的捨入誤差。
            for _ in 0..<2 {
                for axis in basis {
                    let projection = VectorMath.dot(y,axis)
                    for i in y.indices { y[i] = y[i].addingProduct(-projection,axis[i]) }
                }
            }
            basis.append(try SphereMath.normalize(y))
        }
        return VectorMath.transpose(basis)
    }
}

/// 以零均值多元常態的方向為觀測值。尺度矩陣乘上任意正數，分配保持不變。
public struct AngularCentralGaussianDistribution: VectorLaw {
    public let scale: [[Double]]
    private let factor: TriangularFactor
    private let normal: EllipticalSampler

    public init(scale: [[Double]]) throws {
        guard scale.count >= 2 else { throw ProbabilityError.invalidParameter("角中央高斯維度") }
        factor = try TriangularFactor(positiveDefinite: scale)
        normal = try EllipticalSampler(location: [Double](repeating: 0, count: scale.count), scale: scale)
        self.scale = scale
    }

    public var mean: [Double] { normal.location }

    /// 對 Y ~ N(0,Σ) 以拉氏積分求 E[YYᵀ / (YᵀY)]。容許誤差是各元素的絕對誤差目標。
    public func covariance(tolerance: Double = 1e-9) throws -> [[Double]] {
        guard (1e-12...1e-2).contains(tolerance) else {
            throw ProbabilityError.invalidParameter("角中央高斯積分容許誤差")
        }
        let d = scale.count, identity = VectorMath.diagonal(d)
        let largest = scale.indices.reduce(0.0) { max($0,scale[$1][$1]) }
        let trace = compensatedSum(scale.indices.lazy.map { scale[$0][$0] / largest })
        let normalized = scale.map { row in row.map { ($0 / largest) / trace } }
        // t = exp(s)，B = I + tΣ。積分核為 (I−B⁻¹) / (2√|B|)。
        // 尺度的跡標準化後，左、右尾的跡分別不超過 t/2 與 1/√(1+t)。
        let left = log(tolerance / 8), right = -2 * left
        var panels = Int(ceil(right - left)), previous = VectorMath.diagonal(d,0)
        for level in 0..<7 {
            let step = (right - left) / Double(panels)
            var result = previous.map { row in row.map { $0 * 0.5 } }
            for k in stride(from: level == 0 ? 0 : 1, through: panels, by: level == 0 ? 1 : 2) {
                if k & 31 == 0 { try Task.checkCancellation() }
                let t = exp(left + step * Double(k))
                var b = normalized.map { row in row.map { t * $0 } }
                for i in b.indices { b[i][i] += 1 }
                guard let l = try? TriangularFactor(positiveDefinite: b) else {
                    throw ProbabilityError.numerical("角中央高斯積分矩陣")
                }
                let inverse = try VectorMath.gram(VectorMath.transpose(l.solve(identity)))
                let factor = step * exp(-l.logDeterminant) * (k == 0 || k == panels ? 0.25 : 0.5)
                for i in b.indices {
                    for j in b.indices {
                        result[i][j] = result[i][j].addingProduct(factor,identity[i][j] - inverse[i][j])
                    }
                }
            }
            if level > 0 {
                var error = 0.0
                for i in result.indices {
                    for j in result.indices { error = max(error,abs(result[i][j] - previous[i][j])) }
                }
                let sum = compensatedSum(result.indices.map { result[$0][$0] })
                if error < tolerance / 4 && abs(sum - 1) < tolerance { return result }
            }
            previous = result
            panels *= 2
        }
        throw ProbabilityError.didNotConverge("角中央高斯共變異數")
    }

    public func logDensity(at x: [Double]) throws -> Double {
        guard try SphereMath.onUnitSphere(x, scale.count) else { return -.infinity }
        let y = try factor.solve(x.map { [$0] }).map { $0[0] }
        let value = -SphereMath.logArea(scale.count) - factor.logDeterminant - Double(scale.count) * log(SphereMath.length(y))
        return try VectorMath.logValue(value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        try SphereMath.normalize(normal.normal(using: &rng))
    }
}
