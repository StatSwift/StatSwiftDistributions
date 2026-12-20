import Foundation

/// 固定界限下的設限觀測 min(max(X, lower), upper)。端點為原子，內部保留原密度。
public struct CensoredContinuous: MixedLaw {
    public let base: any ContinuousLaw
    public let lower: Double
    public let upper: Double

    public init(_ base: any ContinuousLaw, lower: Double = -.infinity, upper: Double = .infinity) throws {
        guard lower <= upper, lower < .infinity, upper > -.infinity else {
            throw ProbabilityError.invalidParameter("設限位置")
        }
        _ = try base.quantile(0)
        self.base = base
        self.lower = lower
        self.upper = upper
    }

    private func clip(_ x: Double) -> Double { min(upper, max(lower, x)) }

    public func logProbability(of x: Double) throws -> Double {
        try CompositeProbability.check(x)
        guard x.isFinite else { return -.infinity }
        if x == lower && lower == upper { return 0 }
        if x == lower { return try base.tails(at: x).logLower }
        if x == upper { return try base.tails(at: x).logUpper }
        return -.infinity
    }

    public func logProbability(after a: Double, through b: Double) throws -> Double {
        guard a <= b else { throw ProbabilityError.invalidObservation("區間界限") }
        if a == b || b < lower || a >= upper { return -.infinity }
        if a < lower { return b >= upper ? 0 : try base.tails(at: b).logLower }
        if b >= upper { return try base.tails(at: a).logUpper }
        return try base.logProbability(after: a, through: b)
    }

    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        return lower < x && x < upper ? try base.logDensity(at: x) : -.infinity
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        if x < lower { return .below }
        if x >= upper { return .above }
        return try base.tails(at: x)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let target = try CompositeTarget(p, upperTail: upperTail)
        if let high = target.highEndpoint { return try clip(base.quantile(high ? 1 : 0)) }
        if lower == upper { return lower }
        if lower.isFinite, try !target.below(base.tails(at: lower)) { return lower }
        if upper.isFinite, try target.below(base.tails(at: upper)) { return upper }
        return try clip(base.quantile(p, upperTail: upperTail))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if let mixture = base as? ContinuousMixture {
            return try mixture.weights.moments { i in
                try Self(mixture.components[i], lower: lower, upper: upper)
                    .moments(relativeTolerance: relativeTolerance, maxEvaluations: maxEvaluations)
            }
        }
        let l = try quantile(0), h = try quantile(1)
        if try l == base.quantile(0), try h == base.quantile(1) { return try base.moments() }
        let order = try CompositeMomentOrder.retained(base, lower: l, upper: h)
        return try plan.continuous(order: order, quantile: { try quantile($0) }, tails: tails(at:))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        if lower == upper { return lower }
        return try clip(base.sample(using: &rng))
    }
}

/// 整數設限觀測。下端集中 P(X ≤ lower)，上端集中 P(X ≥ upper)。
public struct CensoredInteger: IntegerLaw {
    public let base: any IntegerLaw
    public let lower: Int?
    public let upper: Int?

    public init(_ base: any IntegerLaw, lower: Int? = nil, upper: Int? = nil) throws {
        if let lower, let upper, lower > upper { throw ProbabilityError.invalidParameter("整數設限位置") }
        _ = try base.tails(at: 0)
        self.base = base
        self.lower = lower
        self.upper = upper
    }

    private func clip(_ k: Int) -> Int { min(upper ?? Int.max, max(lower ?? Int.min, k)) }

    public func logProbability(of k: Int) throws -> Double {
        if clip(k) != k { return -.infinity }
        if lower == k && upper == k { return 0 }
        if lower == k { return try base.tails(at: k).logLower }
        if upper == k { return k == Int.min ? 0 : try base.tails(at: k - 1).logUpper }
        return try base.logProbability(of: k)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        if let lower, k < lower { return .below }
        if let upper, k >= upper { return .above }
        return try base.tails(at: k)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let target = try CompositeTarget(p, upperTail: upperTail)
        if let high = target.highEndpoint {
            if let x = try CompositeProbability.endpoint(base, high: high) { return clip(x) }
            if let bound = high ? upper : lower { return bound }
            throw ProbabilityError.numerical("無窮分位數")
        }
        if let lower, lower == upper { return lower }
        do { return try clip(base.quantile(p, upperTail: upperTail)) }
        catch ProbabilityError.numerical {
            // 原分位數可能超出 Int，但設限後仍能表示。
            return try CompositeTarget.firstInteger { try target.below(tails(at: $0)) }
        }
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if lower == nil && upper == nil { return try base.moments() }
        if let mixture = base as? IntegerMixture {
            return try mixture.weights.moments { i in
                try Self(mixture.components[i], lower: lower, upper: upper)
                    .moments(relativeTolerance: relativeTolerance, maxEvaluations: maxEvaluations)
            }
        }
        var order = CompositeMomentOrder.both
        if lower == nil || upper == nil,
           try CompositeProbability.endpoint(base, high: lower == nil) != nil {
            order = try .init(base.moments())
        }
        return try plan.integer(self, order: order)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        if let lower, lower == upper { return lower }
        return try clip(base.sample(using: &rng))
    }
}
