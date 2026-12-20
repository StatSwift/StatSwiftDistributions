import Foundation

/// 檢定力計算用的非中央分配。t 使用帶正負號的常態位移，F 與貝他使用位移平方和。
public enum NoncentralDistribution: ContinuousLaw, Equatable {
    /// (Z + δ) / √(V/ν)。Z 為標準常態，V 為獨立的中央卡方。
    case studentT(degreesOfFreedom: Double, noncentrality: Double)
    /// (X/m) / (Y/n)。分子為自由度 m 的非中央卡方，分母為自由度 n 的中央卡方。
    case fisherF(numerator: Double, denominator: Double, noncentrality: Double)
    /// X / (X + Y)。X 和 Y 的自由度依序為 2α、2β，僅 X 有非中央參數。
    case beta(alpha: Double, beta: Double, noncentrality: Double)
    /// 兩個獨立的非中央卡方各除以原自由度後取比值。
    case doublyNoncentralF(
        numerator: Double, denominator: Double, numeratorNoncentrality: Double, denominatorNoncentrality: Double
    )
    /// X / (X + Y)，兩個獨立卡方都能指定非中央參數。分母參數專指 Y 的非中央參數。
    case doublyNoncentralBeta(
        alpha: Double, beta: Double, numeratorNoncentrality: Double, denominatorNoncentrality: Double
    )

    private enum Model {
        case student(NoncentralT)
        case ratio(NoncentralRatio)
    }

    private func model() throws -> Model {
        switch self {
        case let .studentT(df, delta):
            try ProbabilityMath.positive(df / 2)
            guard delta.isFinite else { throw ProbabilityError.invalidParameter("非中央 t 的常態位移") }
            return .student(NoncentralT(df: df, delta: delta))
        case let .fisherF(m, n, l):
            return .ratio(try NoncentralRatio(m / 2, n / 2, l, 0, fisher: true))
        case let .beta(a, b, l):
            return .ratio(try NoncentralRatio(a, b, l, 0, fisher: false))
        case let .doublyNoncentralF(m, n, l, r):
            return .ratio(try NoncentralRatio(m / 2, n / 2, l, r, fisher: true))
        case let .doublyNoncentralBeta(a, b, l, r):
            return .ratio(try NoncentralRatio(a, b, l, r, fisher: false))
        }
    }

    public func logDensity(at x: Double) throws -> Double {
        let model = try model()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        guard x.isFinite else { return -.infinity }
        switch model {
        case let .student(law): return try law.logDensity(x)
        case let .ratio(law): return try law.logDensity(x)
        }
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        let model = try model()
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x == -.infinity { return .below }
        if x == .infinity { return .above }
        switch model {
        case let .student(law): return try law.tails(x)
        case let .ratio(law): return try law.tails(x)
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        switch try model() {
        case let .student(law):
            return try StatisticQuantile.solve(p, upperTail, lower: -.infinity, start: asinh(law.delta), tails: law.tails)
        case let .ratio(law):
            return try StatisticQuantile.solve(p, upperTail, upper: law.fisher ? .infinity : 1, tails: law.tails)
        }
    }

    public func moments() throws -> DistributionMoments {
        switch try model() {
        case let .student(law): return try law.moments()
        case let .ratio(law): return try law.moments()
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        switch try model() {
        case let .student(law):
            let z = rng.standardNormal() + law.delta
            return try RandomMath.finite(z * rng.studentScale(law.df, scale: 1))
        case let .ratio(law): return try law.sample(using: &rng)
        }
    }
}
