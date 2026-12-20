import Foundation

/// 檢定統計量在虛無假設下的分配。
public enum TestStatisticDistribution: ContinuousLaw, Equatable {
    /// 獨立標準常態樣本的全距除以獨立的 √(V/ν)。自由度為正無窮時分母固定為 1。
    case studentizedRange(groups: Int, degreesOfFreedom: Double)

    /// 連續、完全指定的虛無分配下，單一樣本的 D⁺ 或 D⁻。不乘以 √n。
    case kolmogorovSmirnovOneSided(sampleSize: Int)
    /// 連續、完全指定的虛無分配下，單一樣本的 max(D⁺, D⁻)。不乘以 √n。
    case kolmogorovSmirnovTwoSided(sampleSize: Int)

    /// Cramér–von Mises 的 W² 極限分配。
    case cramerVonMisesLimit
    /// Anderson–Darling 的 A² 極限分配。虛無分配的參數須事先指定。
    case andersonDarlingLimit
    /// Kuiper 統計量 √n (D⁺ + D⁻) 的極限分配。
    case kuiperLimit
    /// Watson U² 的極限分配，採扣除平均差後的平方積分。
    case watsonU2Limit

    private func model() throws -> any ContinuousLaw {
        switch self {
        case let .studentizedRange(k, df): return try StudentizedRange(k, df)
        case let .kolmogorovSmirnovOneSided(n): return try FiniteKS(n, twoSided: false)
        case let .kolmogorovSmirnovTwoSided(n): return try FiniteKS(n, twoSided: true)
        case .cramerVonMisesLimit: return BridgeStatistic.cramerVonMises
        case .andersonDarlingLimit: return BridgeStatistic.andersonDarling
        case .kuiperLimit: return BridgeStatistic.kuiper
        case .watsonU2Limit: return BridgeStatistic.watson
        }
    }

    public func logDensity(at x: Double) throws -> Double { try model().logDensity(at: x) }
    public func tails(at x: Double) throws -> ProbabilityTails { try model().tails(at: x) }
    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try model().quantile(p, upperTail: upperTail)
    }
    public func moments() throws -> DistributionMoments { try model().moments() }
    public func sample(using rng: inout SimulationRNG) throws -> Double { try model().sample(using: &rng) }
}
