import Foundation

/// 矩形機率的估計值與計算狀態。
public struct RectangleProbability: Sendable, Equatable {
    public enum Method: Sendable, Equatable {
        /// 只剩一個有界座標，使用一維的尾機率。
        case univariate
        /// 逐層條件化的確定性求積。
        case quadrature
        /// 隨機平移格點的擬蒙地卡羅。
        case lattice
    }

    public let value: Double
    /// 誤差的估計，不是嚴格的誤差界。格點法為 3.5 倍標準誤，求積為前後兩次細分的差。
    public let errorEstimate: Double
    public let evaluations: Int
    /// errorEstimate 是否不超過要求的容許差。
    public let converged: Bool
    public let method: Method
}

extension EllipticalDistribution {
    /// P(lower ≤ X ≤ upper)，界限可為正負無窮。
    ///
    /// 容許差取 absoluteTolerance 與 relativeTolerance × 機率中較大者。
    /// 求值次數達到 maximumEvaluations 時傳回目前的估計，converged 為 false。
    /// 相同種子與參數得到相同結果。
    public func rectangleProbability(
        lower: [Double], upper: [Double], absoluteTolerance: Double = 1e-5, relativeTolerance: Double = 0,
        maximumEvaluations: Int = 5_000_000, seed: UInt64 = 1992
    ) throws -> RectangleProbability {
        guard lower.count == dimension, upper.count == dimension else {
            throw ProbabilityError.invalidObservation("矩形界限的維度")
        }
        guard zip(lower, upper).allSatisfy({ $0 <= $1 }) else {
            throw ProbabilityError.invalidObservation("矩形的下界須不大於上界")
        }
        guard absoluteTolerance >= 0, relativeTolerance >= 0, absoluteTolerance.isFinite, relativeTolerance.isFinite,
              absoluteTolerance > 0 || relativeTolerance > 0, maximumEvaluations > 0 else {
            throw ProbabilityError.invalidParameter("矩形機率的容許差或求值上限")
        }
        func exact(_ p: Double) -> RectangleProbability {
            .init(value: p, errorEstimate: 0, evaluations: 0, converged: true, method: .univariate)
        }
        if zip(lower, upper).contains(where: { $0 == $1 }) { return exact(0) }
        // 兩側皆無界的座標可以直接邊際化。
        let kept = lower.indices.filter { lower[$0] > -.infinity || upper[$0] < .infinity }
        if kept.isEmpty { return exact(1) }
        let sd = kept.map { scale[$0][$0].squareRoot() }
        let a = kept.indices.map { (lower[kept[$0]] - location[kept[$0]]) / sd[$0] }
        let b = kept.indices.map { (upper[kept[$0]] - location[kept[$0]]) / sd[$0] }
        if kept.count == 1 {
            let law: ContinuousDistribution = degreesOfFreedom.map { .studentT(degreesOfFreedom: $0) } ?? .normal()
            let p = try exp(TruncatedContinuous.interval(law, after: a[0], through: b[0]))
            return .init(value: p, errorEstimate: 8 * p.ulp, evaluations: 1, converged: true, method: .univariate)
        }
        let correlation = kept.indices.map { i in
            kept.indices.map { j in i == j ? 1 : scale[kept[i]][kept[j]] / sd[i] / sd[j] }
        }
        let problem = try OrderedRectangle(correlation: correlation, lower: a, upper: b)
        func tolerance(_ p: Double) -> Double { max(absoluteTolerance, relativeTolerance * p) }

        let quadratureLimit = degreesOfFreedom == nil ? 3 : 2
        if kept.count <= quadratureLimit, (degreesOfFreedom ?? 1) >= 0.1 {
            var quadrature = RectangleQuadrature(problem: problem, limit: maximumEvaluations)
            if let result = try quadrature.probability(degreesOfFreedom: degreesOfFreedom),
               result.error <= tolerance(result.value) {
                return .init(
                    value: min(1, result.value), errorEstimate: result.error, evaluations: quadrature.evaluations,
                    converged: true, method: .quadrature
                )
            }
        }
        let lattice = try RectangleLattice(problem: problem, degreesOfFreedom: degreesOfFreedom)
        return try lattice.probability(limit: maximumEvaluations, seed: seed, tolerance: tolerance)
    }
}

/// 標準化後的界限與相關矩陣的 Cholesky 分解，座標已重新排序。
struct OrderedRectangle {
    var lower: [Double]
    var upper: [Double]
    var factor: [[Double]]
    var dimension: Int { lower.count }

    /// 每一步選條件機率最小的座標，尚未積分的座標以截斷常態的期望值代入（Genz 與 Bretz）。
    init(correlation: [[Double]], lower: [Double], upper: [Double]) throws {
        let n = lower.count
        var a = lower, b = upper, r = correlation
        var l = [[Double]](repeating: [Double](repeating: 0, count: n), count: n)
        var expected = [Double](repeating: 0, count: n)
        for i in 0..<n {
            var best = i, smallest = Double.infinity
            for j in i..<n {
                var pivot = 1.0, shift = 0.0
                for k in 0..<i {
                    pivot -= l[j][k] * l[j][k]
                    shift += l[j][k] * expected[k]
                }
                guard pivot > 0 else { throw ProbabilityError.numerical("矩形機率的 Cholesky 樞紐") }
                let root = pivot.squareRoot()
                let p = NormalInterval((a[j] - shift) / root, (b[j] - shift) / root).probability
                if p < smallest { (best, smallest) = (j, p) }
            }
            if best != i {
                a.swapAt(i, best)
                b.swapAt(i, best)
                l.swapAt(i, best)
                r.swapAt(i, best)
                for k in 0..<n { r[k].swapAt(i, best) }
            }
            for j in i..<n {
                var value = r[j][i]
                for k in 0..<i { value = value.addingProduct(-l[j][k], l[i][k]) }
                if j == i {
                    guard value > 0 else { throw ProbabilityError.numerical("矩形機率的 Cholesky 樞紐") }
                    l[i][i] = value.squareRoot()
                } else {
                    l[j][i] = value / l[i][i]
                }
            }
            let shift = (0..<i).reduce(0) { $0 + l[i][$1] * expected[$1] }
            expected[i] = NormalInterval((a[i] - shift) / l[i][i], (b[i] - shift) / l[i][i]).mean
        }
        self.lower = a
        self.upper = b
        factor = l
    }
}

/// 標準常態落在 [a, b] 的機率與反函數。區間以上尾為主時先反射，保留小機率的有效位數。
struct NormalInterval {
    let probability: Double
    private let lower, upper, start: Double
    private let reflected: Bool

    init(_ a: Double, _ b: Double) {
        reflected = a > 0
        (lower, upper) = a > 0 ? (-b, -a) : (a, b)
        start = Self.below(lower)
        let width = upper - lower
        if width < 0.002 {
            // 很窄時展開密度，避免兩個相近的累積機率相減。
            let z = lower + 0.5 * width, zz = z * z
            let density = exp(-0.5 * zz - ProbabilityMath.halfLogTwoPi)
            if width * (1 + abs(z)) < 0.002 {
                probability = density * width * (1 + width * width * (zz - 1) / 24)
                return
            }
        }
        probability = max(0, Self.below(upper) - start)
    }

    static func below(_ x: Double) -> Double { 0.5 * erfc(-x * 0.5.squareRoot()) }

    /// 區間內條件分配的第 w 分位數。
    func quantile(_ w: Double) -> Double {
        // 限制在開區間內，避免捨入後得到無窮大的座標。
        let p = min(1.0.nextDown, max(.leastNormalMagnitude, start + w * probability))
        let y = min(upper, max(lower, Self.inverse(p)))
        return reflected ? -y : y
    }

    /// 截斷常態的期望值，只用於決定座標順序。
    var mean: Double {
        guard probability > 1e-280 else {
            let near = upper < 0 ? upper : max(lower, min(upper, 0))
            return reflected ? -near : near
        }
        func density(_ z: Double) -> Double { exp(-0.5 * z * z - ProbabilityMath.halfLogTwoPi) }
        let m = max(lower, min(upper, (density(lower) - density(upper)) / probability))
        return reflected ? -m : m
    }

    /// 標準常態分位數，Wichura（1988）演算法 AS 241 的 PPND16 有理式，相對誤差約 10⁻¹⁶。
    static func inverse(_ p: Double) -> Double {
        func ratio(_ x: Double, _ top: [Double], _ bottom: [Double]) -> Double {
            var n = 0.0, d = 0.0
            for i in top.indices.reversed() {
                n = n * x + top[i]
                d = d * x + bottom[i]
            }
            return n / d
        }
        if p <= 0 { return -.infinity }
        if p >= 1 { return .infinity }
        let q = p - 0.5
        if abs(q) <= 0.425 { return q * ratio(0.180625 - q * q, centerTop, centerBottom) }
        let r = (-log(min(p, 1 - p))).squareRoot()
        let z = r <= 5 ? ratio(r - 1.6, middleTop, middleBottom) : ratio(r - 5, tailTop, tailBottom)
        return q < 0 ? -z : z
    }

    private static let centerTop = [
        3.3871328727963666080, 1.3314166789178437745e2, 1.9715909503065514427e3, 1.3731693765509461125e4,
        4.5921953931549871457e4, 6.7265770927008700853e4, 3.3430575583588128105e4, 2.5090809287301226727e3
    ]
    private static let centerBottom = [
        1, 4.2313330701600911252e1, 6.8718700749205790830e2, 5.3941960214247511077e3,
        2.1213794301586595867e4, 3.9307895800092710610e4, 2.8729085735721942674e4, 5.2264952788528545610e3
    ]
    private static let middleTop = [
        1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550, 3.64784832476320460504,
        1.27045825245236838258, 2.41780725177450611770e-1, 2.27238449892691845833e-2, 7.74545014278341407640e-4
    ]
    private static let middleBottom = [
        1, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
        1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4, 1.05075007164441684324e-9
    ]
    private static let tailTop = [
        6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580, 2.96560571828504891230e-1,
        2.65321895265761230930e-2, 1.24266094738807843860e-3, 2.71155556874348757815e-5, 2.01033439929228813265e-7
    ]
    private static let tailBottom = [
        1, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
        7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7, 2.04426310338993978564e-15
    ]
}
