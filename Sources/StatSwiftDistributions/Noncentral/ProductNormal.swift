import Foundation

/// 二元常態 (X, Y) 的乘積 XY，例如中介效果 a·b 的抽樣分配。
///
/// 以 A = X/σx、B = Y/σy 表示時，AB = ((A+B)² − (A−B)²)/4。A+B 與 A−B 獨立，
/// 所以 XY 是兩個一自由度非中央卡方的加權和，權重為 σxσy(1+ρ)/2 與 −σxσy(1−ρ)/2。
public struct ProductNormalDistribution: ContinuousLaw, Equatable {
    /// 依序為 X 與 Y 的平均數、標準差。
    public let means: (Double, Double)
    public let standardDeviations: (Double, Double)
    public let correlation: Double
    private let quadratic: WeightedChiSquareDistribution

    public init(
        means: (Double, Double), standardDeviations: (Double, Double), correlation: Double = 0
    ) throws {
        let (sx, sy) = standardDeviations
        guard means.0.isFinite, means.1.isFinite else { throw ProbabilityError.invalidParameter("常態乘積的平均數") }
        try ProbabilityMath.positive(sx, sy)
        guard abs(correlation) < 1 else { throw ProbabilityError.invalidParameter("相關係數須介於 −1 與 1") }
        self.means = means
        self.standardDeviations = standardDeviations
        self.correlation = correlation
        let a = means.0 / sx, b = means.1 / sy, unit = sx * sy
        guard unit > 0, unit.isFinite else { throw ProbabilityError.numerical("常態乘積的尺度") }
        let plus = 1 + correlation, minus = 1 - correlation
        quadratic = try WeightedChiSquareDistribution(
            weights: [0.5 * unit * plus, -0.5 * unit * minus],
            noncentralities: [(a + b) * (a + b) / (2 * plus), (a - b) * (a - b) / (2 * minus)]
        )
    }

    public static func == (a: Self, b: Self) -> Bool {
        a.means == b.means && a.standardDeviations == b.standardDeviations && a.correlation == b.correlation
    }

    /// 原點的密度為正無窮，是可積的對數奇異點。
    public func logDensity(at x: Double) throws -> Double { try quadratic.logDensity(at: x) }

    public func tails(at x: Double) throws -> ProbabilityTails { try quadratic.tails(at: x) }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try quadratic.quantile(p, upperTail: upperTail)
    }

    public func moments() throws -> DistributionMoments {
        let (mx, my) = means, (sx, sy) = standardDeviations
        let common = correlation * sx * sy
        // 前三項是線性部分 μy X + μx Y 的變異數，寫成平方和以避免相消。
        let first = my * sx + correlation * mx * sy
        let second = mx * sy * sqrt((1 - correlation) * (1 + correlation))
        let variance = first * first + second * second + sx * sy * sx * sy + common * common
        return try .init(mx * my + common, variance)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let z = rng.standardNormal(), own = rng.standardNormal()
        let other = correlation * z + sqrt((1 - correlation) * (1 + correlation)) * own
        let x = means.0.addingProduct(standardDeviations.0, z)
        return try RandomMath.finite(x * means.1.addingProduct(standardDeviations.1, other))
    }
}
