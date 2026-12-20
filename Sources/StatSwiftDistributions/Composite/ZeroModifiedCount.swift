import Foundation

/// 非負整數分配的零膨脹與門檻模型。兩者只有後者會排除原始分配的零。
public struct ZeroModifiedCount: IntegerLaw {
    public let base: any IntegerLaw
    public let zeroWeight: Double
    public let isHurdle: Bool
    private let remainder: any IntegerLaw
    private let logZero: Double
    private let logRest: Double

    /// 機率 probability 用於額外的零，原始分配仍可能產生零。
    public static func zeroInflated(_ base: any IntegerLaw, probability: Double) throws -> Self {
        try Self(base, probability, hurdle: false)
    }

    /// 零的總機率等於 probability，其餘從條件分配 X | X > 0 抽出。
    public static func hurdle(_ base: any IntegerLaw, probability: Double) throws -> Self {
        try Self(base, probability, hurdle: true)
    }

    private init(_ base: any IntegerLaw, _ p: Double, hurdle: Bool) throws {
        try CompositeProbability.parameter(p)
        guard try base.tails(at: -1).logLower == -.infinity else {
            throw ProbabilityError.invalidParameter("零機率調整需要非負整數分配")
        }
        self.base = base
        zeroWeight = p
        isHurdle = hurdle
        logZero = log(p)
        logRest = log1p(-p)
        remainder = hurdle && p < 1 ? try TruncatedInteger(base, lower: 1) : base
    }

    public func logProbability(of k: Int) throws -> Double {
        if k < 0 { return -.infinity }
        if zeroWeight == 1 { return k == 0 ? 0 : -.infinity }
        if k == 0 && isHurdle { return logZero }
        let term = try logRest + remainder.logProbability(of: k)
        return k == 0 ? min(0, ProbabilityMath.logAdd(logZero, term)) : term
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        if k < 0 { return .below }
        if zeroWeight == 1 { return .above }
        let t = try remainder.tails(at: k)
        return try CompositeProbability.tails(ProbabilityMath.logAdd(logZero, logRest + t.logLower),
                                              logRest + t.logUpper)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let target = try CompositeTarget(p, upperTail: upperTail)
        if zeroWeight == 1 { return 0 }
        if zeroWeight == 0 { return try remainder.quantile(p, upperTail: upperTail) }
        return try target.integer(endpoint: { high in
            high ? try remainder.quantile(1) : 0
        }, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        _ = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        let weights = try MixtureWeights(count: 2, logWeights: [logZero, logRest])
        return try weights.moments { i in
            if i == 0 { return try .init(0, 0) }
            if let d = remainder as? TruncatedInteger {
                return try d.moments(relativeTolerance: relativeTolerance, maxEvaluations: maxEvaluations)
            }
            return try remainder.moments()
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        if zeroWeight == 1 || (zeroWeight > 0 && rng.uniform() < zeroWeight) { return 0 }
        return try remainder.sample(using: &rng)
    }
}
