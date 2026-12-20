import Foundation

/// 條件分配 X | lower ≤ X ≤ upper。區間機率以對數保存，可低於一般機率的表示範圍。
public struct TruncatedContinuous: ContinuousLaw {
    public let base: any ContinuousLaw
    public let lower: Double
    public let upper: Double
    public let logNormalization: Double
    private let left: ProbabilityTails
    private let right: ProbabilityTails
    private let conditional: ContinuousMixture?

    public init(_ base: any ContinuousLaw, lower: Double = -.infinity, upper: Double = .infinity) throws {
        guard lower < upper else { throw ProbabilityError.invalidParameter("截斷區間") }
        guard let result = try Self(retaining: base, lower, upper) else {
            throw ProbabilityError.invalidParameter("截斷區間機率為零")
        }
        self = result
    }

    static func interval(_ base: any ContinuousLaw, after a: Double, through b: Double) throws -> Double {
        guard a <= b else { throw ProbabilityError.invalidObservation("區間界限") }
        return try Self(retaining: base, a, b)?.logNormalization ?? -.infinity
    }

    private init?(retaining base: any ContinuousLaw, _ a: Double, _ b: Double) throws {
        let l = max(a, try base.quantile(0)), h = min(b, try base.quantile(1))
        guard l < h else { return nil }
        self.base = base
        if let mixture = base as? ContinuousMixture {
            // 成分的支撐集可能不相連，極小成分也可能完全消失在兩個總累積機率之差中。
            var laws: [any ContinuousLaw] = [], logs: [Double] = []
            var z = -Double.infinity
            for i in mixture.weights.active {
                if let part = try Self(retaining: mixture.components[i], l, h) {
                    let weight = mixture.logWeights[i] + part.logNormalization
                    laws.append(part)
                    logs.append(weight)
                    z = ProbabilityMath.logAdd(z, weight)
                }
            }
            if laws.isEmpty { return nil }
            let kept = try ContinuousMixture(components: laws, logWeights: logs)
            conditional = kept
            lower = try kept.quantile(0)
            upper = try kept.quantile(1)
            left = .below
            right = .above
            logNormalization = min(0, z)
        } else {
            conditional = nil
            lower = l
            upper = h
            left = try base.tails(at: l)
            right = try base.tails(at: h)
            let z = try Self.mass(base, l, h, left, right)
            if z == -.infinity { return nil }
            guard z <= 1e-12 else { throw ProbabilityError.numerical("截斷區間機率") }
            logNormalization = min(0, z)
        }
    }

    private static func mass(
        _ law: any ContinuousLaw, _ a: Double, _ b: Double, _ left: ProbabilityTails, _ right: ProbabilityTails
    ) throws -> Double {
        try CompositeProbability.interval(left, right) {
            let width = b - a
            guard width > 0, width.isFinite else { throw ProbabilityError.numerical("窄區間長度") }
            let average = try CompositeQuadrature.logIntegral { u in
                let x = u < 0.5 ? a.addingProduct(width, u) : b.addingProduct(-width, 1 - u)
                return try law.logDensity(at: x)
            }
            return log(width) + average
        }
    }

    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        if x < lower || x > upper { return -.infinity }
        if let conditional { return try conditional.logDensity(at: x) }
        return try base.logDensity(at: x) - logNormalization
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        if x <= lower { return .below }
        if x >= upper { return .above }
        if let conditional { return try conditional.tails(at: x) }
        let t = try base.tails(at: x)
        let l = try Self.mass(base, lower, x, left, t)
        let r = try Self.mass(base, x, upper, t, right)
        return try CompositeProbability.tails(l - logNormalization, r - logNormalization)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try CompositeTarget(p, upperTail: upperTail).real(lower: lower, upper: upper, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    /// 數值動差以中位數為中心積分左右尾端。相對容許誤差是收斂準則，非已證明的誤差界。
    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if let conditional {
            return try conditional.weights.moments { i in
                if let part = conditional.components[i] as? Self {
                    return try part.moments(relativeTolerance: relativeTolerance, maxEvaluations: maxEvaluations)
                }
                return try conditional.components[i].moments()
            }
        }
        if try lower == base.quantile(0), try upper == base.quantile(1) { return try base.moments() }
        if let original = base as? ContinuousDistribution {
            switch original {
            case .uniform:
                return try ContinuousDistribution.uniform(lower: lower, upper: upper).moments()
            case .pareto(_, let shape) where upper == .infinity:
                return try ContinuousDistribution.pareto(minimum: lower, shape: shape).moments()
            case .exponential(let rate) where upper == .infinity:
                return try .init(lower + 1 / rate, 1 / rate / rate)
            default: break
            }
        }
        let width = upper - lower
        if width.isFinite, width < 1e8 * max(lower.ulp, upper.ulp) {
            // 區間內可表示的實數很少時，在 [0,1] 先計算無因次的位移與變異數。
            var remaining = maxEvaluations
            func logWeight(_ u: Double) throws -> Double {
                let x = lower.addingProduct(width, u)
                return try logDensity(at: x) + log(width)
            }
            let mean = try exp(CompositeQuadrature.logIntegral(tolerance: plan.tolerance, remaining: &remaining) {
                try logWeight($0) + log($0)
            })
            let variance = try exp(CompositeQuadrature.logIntegral(tolerance: plan.tolerance, remaining: &remaining) {
                try logWeight($0) + 2 * log(abs($0 - mean))
            })
            return try .init(lower.addingProduct(width, mean), width * (width * variance))
        }
        let order = try CompositeMomentOrder.retained(base, lower: lower, upper: upper)
        return try plan.continuous(order: order, quantile: { try quantile($0) }, tails: tails(at:))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try quantile(rng.uniform())
    }
}
