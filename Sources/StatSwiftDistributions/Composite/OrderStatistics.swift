import Foundation

/// F(X₍ₖ₎) 的連續情形為 Beta(k, n−k+1)。離散情形則將貝他分配通過原分位數函數。
private struct OrderTransform: Sendable {
    let rank: Int
    let size: Int
    let a: Double
    let b: Double
    let normalizer: Double

    init(_ rank: Int, _ size: Int) throws {
        guard rank > 0, rank <= size, size <= CountDistribution.largestCount else {
            throw ProbabilityError.invalidParameter("次序統計量的名次或樣本數")
        }
        self.rank = rank
        self.size = size
        a = Double(rank)
        b = Double(size - rank + 1)
        normalizer = DistributionFunctions.logBetaNormalizer(a, b)
    }

    func apply(_ t: ProbabilityTails) throws -> ProbabilityTails {
        if size == 1 || t.logLower == -.infinity || t.logUpper == -.infinity { return t }
        return try ProbabilityMath.betaTails(a, b, logX: t.logLower, logY: t.logUpper)
    }

    func logDerivative(_ l: Double, _ r: Double) -> Double {
        if a == 1 && b == 1 { return 0 }
        if a == 1 { return normalizer + (b - 1) * r }
        if b == 1 { return normalizer + (a - 1) * l }
        if l == -.infinity || r == -.infinity { return -.infinity }
        if min(a, b) >= 10 {
            return ProbabilityMath.betaFront(a, b, logX: l, logY: r) - l - r
        }
        return normalizer + (a - 1) * l + (b - 1) * r
    }

    func draw(using rng: inout SimulationRNG) throws -> (p: Double, upper: Bool) {
        let u = try rng.logUnitGamma(a), v = try rng.logUnitGamma(b)
        let p = exp(-ProbabilityMath.softplus(abs(u - v)))
        guard p > 0 else { throw ProbabilityError.numerical("次序統計量抽樣") }
        return (p, u > v)
    }
}

extension CompositeMomentOrder {
    /// 若一側尾機率漸近為常數乘 x⁻ᵅ，取次序統計量後只需調整該側次方。
    static func tailPowers(_ base: any ContinuousLaw) -> (left: Double, right: Double)? {
        if let d = base as? AffineContinuous, let powers = tailPowers(d.base) {
            return d.scale > 0 ? powers : (powers.right, powers.left)
        }
        if let d = base as? TruncatedContinuous, let powers = tailPowers(d.base) {
            return (d.lower.isFinite ? .infinity : powers.left, d.upper.isFinite ? .infinity : powers.right)
        }
        if let d = base as? ContinuousOrderStatistic, let powers = tailPowers(d.base) {
            return (Double(d.rank) * powers.left, Double(d.sampleSize - d.rank + 1) * powers.right)
        }
        if let d = base as? ContinuousMixture {
            var l = Double.infinity, r = Double.infinity
            for i in d.weights.active {
                guard let powers = tailPowers(d.components[i]) else { return nil }
                l = min(l, powers.left)
                r = min(r, powers.right)
            }
            return (l, r)
        }
        guard let d = base as? ContinuousDistribution else { return nil }
        switch d {
        case .pareto(_, let shape), .inverseGamma(let shape, _): return (.infinity, shape)
        case .fisherF(_, let df): return (.infinity, df / 2)
        case .cauchy: return (1, 1)
        case .studentT(let df, _, _): return (df, df)
        default: return (.infinity, .infinity)
        }
    }

    static func power(_ value: Double) -> Self {
        if value <= 1 { return .neither }
        return value <= 2 ? .meanOnly : .both
    }
}

/// 同一連續分配獨立抽樣 sampleSize 次後由小到大的第 rank 個值。名次從 1 起算。
public struct ContinuousOrderStatistic: ContinuousLaw {
    public let base: any ContinuousLaw
    private let order: OrderTransform
    public var rank: Int { order.rank }
    public var sampleSize: Int { order.size }

    public init(_ base: any ContinuousLaw, rank: Int, sampleSize: Int) throws {
        order = try OrderTransform(rank, sampleSize)
        _ = try base.quantile(0)
        self.base = base
    }

    public func logDensity(at x: Double) throws -> Double {
        let f = try base.logDensity(at: x)
        if f == -.infinity || sampleSize == 1 { return f }
        let t = try base.tails(at: x)
        let value = f + order.logDerivative(t.logLower, t.logUpper)
        if !value.isNaN { return value }
        let lower = t.logLower == -.infinity
        let power = try CompositeEndpointPower.of(base, lower: lower)
        let rank = lower ? order.a : order.b
        let boundary = CompositeEndpointPower(
            exponent: rank * power.exponent,
            logCoefficient: order.normalizer - log(rank) + rank * power.logCoefficient)
        return try boundary.logDensityLimit()
    }

    public func tails(at x: Double) throws -> ProbabilityTails { try order.apply(base.tails(at: x)) }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try CompositeTarget(p, upperTail: upperTail)
            .real(lower: base.quantile(0), upper: base.quantile(1), tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if sampleSize == 1 { return try base.moments() }
        var available = CompositeMomentOrder.both
        if let exponents = CompositeMomentOrder.tailPowers(base) {
            available = .power(min(order.a * exponents.left, order.b * exponents.right))
        }
        return try plan.continuous(order: available, quantile: { try quantile($0) }, tails: tails(at:))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        if sampleSize == 1 { return try base.sample(using: &rng) }
        let u = try order.draw(using: &rng)
        return try base.quantile(u.p, upperTail: u.upper)
    }
}

/// 同一整數分配的第 rank 個次序統計量。相同的觀測值各自佔一個名次。
public struct IntegerOrderStatistic: IntegerLaw {
    public let base: any IntegerLaw
    private let order: OrderTransform
    public var rank: Int { order.rank }
    public var sampleSize: Int { order.size }

    public init(_ base: any IntegerLaw, rank: Int, sampleSize: Int) throws {
        order = try OrderTransform(rank, sampleSize)
        _ = try base.tails(at: 0)
        self.base = base
    }

    public func logProbability(of k: Int) throws -> Double {
        let mass = try base.logProbability(of: k)
        if mass == -.infinity || sampleSize == 1 { return mass }
        let l = k == Int.min ? ProbabilityTails.below : try base.tails(at: k - 1)
        let r = try base.tails(at: k)
        let result = try CompositeProbability.interval(order.apply(l), order.apply(r)) {
            // 整數 k 的均勻分位數區間寬度就是原質量，直接對該區間積分。
            try mass + CompositeQuadrature.logIntegral { u in
                let left = ProbabilityMath.logAdd(l.logLower, mass + log(u))
                let right = ProbabilityMath.logAdd(r.logUpper, mass + log1p(-u))
                return order.logDerivative(left, right)
            }
        }
        return min(0, result)
    }

    public func tails(at k: Int) throws -> ProbabilityTails { try order.apply(base.tails(at: k)) }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        try CompositeTarget(p, upperTail: upperTail)
            .integer(endpoint: { try base.quantile($0 ? 1 : 0) }, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if sampleSize == 1 { return try base.moments() }
        return try plan.integer(self)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        if sampleSize == 1 { return try base.sample(using: &rng) }
        let u = try order.draw(using: &rng)
        return try base.quantile(u.p, upperTail: u.upper)
    }
}
