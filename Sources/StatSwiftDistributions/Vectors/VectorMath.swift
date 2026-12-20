import Foundation

enum VectorMath {
    typealias Matrix = [[Double]]

    static func check(_ x: [Double], count: Int) throws {
        guard x.count == count, x.allSatisfy(\.isFinite) else {
            throw ProbabilityError.invalidObservation("向量維度或數值")
        }
    }

    static func check(_ x: Matrix, rows: Int, columns: Int) throws {
        guard x.count == rows, x.allSatisfy({ $0.count == columns && $0.allSatisfy(\.isFinite) }) else {
            throw ProbabilityError.invalidObservation("矩陣維度或數值")
        }
    }

    static func check(_ a: (Int,Int), _ b: (Int,Int), rows: Int, columns: Int) throws {
        guard [a,b].allSatisfy({ (0..<rows).contains($0.0) && (0..<columns).contains($0.1) }) else {
            throw ProbabilityError.invalidObservation("矩陣元素索引")
        }
    }

    static func finite(_ x: Double) throws -> Double {
        guard x.isFinite else { throw ProbabilityError.numerical("多元分配") }
        return x
    }

    static func logValue(_ x: Double) throws -> Double {
        guard x.isFinite || x == -.infinity else { throw ProbabilityError.numerical("多元對數密度或質量") }
        return x
    }

    static func dot(_ x: [Double], _ y: [Double]) -> Double {
        compensatedSum(x.indices.lazy.map { x[$0] * y[$0] })
    }

    static func diagonal(_ n: Int, _ value: Double = 1) -> Matrix {
        var a = Matrix(repeating: [Double](repeating: 0, count: n), count: n)
        for i in 0..<n { a[i][i] = value }
        return a
    }

    static func transpose(_ x: Matrix) -> Matrix {
        x[0].indices.map { j in x.map { $0[j] } }
    }

    /// 算出 XXᵀ，同一個純量填入對稱的兩個位置。
    static func gram(_ x: Matrix) -> Matrix {
        var a = diagonal(x.count, 0)
        for i in x.indices {
            for j in 0...i {
                let v = dot(x[i], x[j])
                a[i][j] = v
                a[j][i] = v
            }
        }
        return a
    }

    /// 以 Givens 旋轉逐欄更新 Cholesky 分解，求 log|I + XXᵀ|，避免先平方巨大元素。
    static func logIdentityPlusGram(_ x: Matrix) throws -> Double {
        var l = diagonal(x.count), total = CompensatedSum()
        for column in transpose(x) {
            var u = column
            for j in l.indices where u[j] != 0 {
                let a = l[j][j], b = u[j], r = try finite(hypot(a,b))
                let c = a / r, s = b / r
                total.add(ProbabilityMath.softplus(2 * (log(abs(b)) - log(a))))
                l[j][j] = r
                for i in (j+1)..<l.count {
                    let y = l[i][j]
                    l[i][j] = (c * y).addingProduct(s, u[i])
                    u[i] = (c * u[i]).addingProduct(-s, y)
                }
            }
        }
        return try finite(total.value)
    }

    static func checkedSample(_ x: Matrix) throws -> Matrix {
        guard (try? TriangularFactor(positiveDefinite: x)) != nil else {
            throw ProbabilityError.numerical("抽樣結果無法判定為正定矩陣")
        }
        return x
    }

    static func gammaIncrement(_ shape: Double, by increment: Double) -> Double {
        DistributionFunctions.logBetaNormalizer(shape, increment) + DistributionFunctions.logGammaPositive(increment)
    }
}

/// 限內部使用。由既有正定矩陣分解或 Bartlett 抽樣產生下三角矩陣。
struct TriangularFactor: Sendable {
    let lower: [[Double]]
    var logDeterminant: Double { compensatedSum(lower.indices.lazy.map { log(lower[$0][$0]) }) }

    init(positiveDefinite x: [[Double]]) throws {
        do {
            let packed = try EllipticalSampler(location: [Double](repeating: 0, count: x.count), scale: x).lower
            lower = packed.map { $0 + [Double](repeating: 0, count: x.count - $0.count) }
        } catch {
            throw ProbabilityError.invalidParameter("須為對稱正定矩陣")
        }
    }

    /// 第 i 個對角的平方為自由度 ν−i 的卡方。由最小自由度往前推，可保留極小正值。
    init(bartlett dimension: Int, lastDegrees: Double, using rng: inout SimulationRNG) throws {
        var a = VectorMath.diagonal(dimension, 0)
        for i in 0..<dimension {
            let shape = 0.5 * (lastDegrees + Double(dimension - i - 1))
            let logChi = try 0.5 * (rng.logUnitGamma(shape) + log(2.0))
            a[i][i] = try RandomMath.positive(exp(logChi))
            for j in 0..<i { a[i][j] = rng.standardNormal() }
        }
        lower = a
    }

    /// 解 LX=Y 或 LᵀX=Y。
    func solve(_ y: [[Double]], transposed: Bool = false) throws -> [[Double]] {
        var x = y
        let n = lower.count
        for step in 0..<n {
            let i = transposed ? n - 1 - step : step
            for j in y[i].indices {
                var u = y[i][j]
                for k in 0..<step {
                    let index = transposed ? n - 1 - k : k
                    let weight = transposed ? lower[index][i] : lower[i][index]
                    u = u.addingProduct(-weight, x[index][j])
                }
                x[i][j] = try VectorMath.finite(u / lower[i][i])
            }
        }
        return x
    }

    func multiply(_ y: [[Double]]) throws -> [[Double]] {
        var x = y
        for i in y.indices {
            for j in y[i].indices {
                var u = 0.0
                for k in 0...i { u = u.addingProduct(lower[i][k], y[k][j]) }
                x[i][j] = try VectorMath.finite(u)
            }
        }
        return x
    }
}
