import Foundation

/// 整數條件分配 X | lower ≤ X ≤ upper。兩端皆包含在內，nil 省略該側限制。
public struct TruncatedInteger: IntegerLaw {
    public let base: any IntegerLaw
    public let lower: Int?
    public let upper: Int?
    public let logNormalization: Double
    private let left: ProbabilityTails
    private let right: ProbabilityTails
    private let conditional: IntegerMixture?

    public init(_ base: any IntegerLaw, lower: Int? = nil, upper: Int? = nil) throws {
        if let lower, let upper, lower > upper { throw ProbabilityError.invalidParameter("整數截斷區間") }
        guard let result = try Self(retaining: base, lower, upper) else {
            throw ProbabilityError.invalidParameter("整數截斷區間機率為零")
        }
        self = result
    }

    static func interval(_ base: any IntegerLaw, after a: Int, through b: Int) throws -> Double {
        guard a <= b else { throw ProbabilityError.invalidObservation("整數區間界限") }
        if a == b { return -.infinity }
        return try Self(retaining: base, a + 1, b)?.logNormalization ?? -.infinity
    }

    private init?(retaining base: any IntegerLaw, _ a: Int?, _ b: Int?) throws {
        self.base = base
        lower = a
        upper = b
        if let mixture = base as? IntegerMixture {
            var laws: [any IntegerLaw] = [], logs: [Double] = []
            var z = -Double.infinity
            for i in mixture.weights.active {
                if let part = try Self(retaining: mixture.components[i], a, b) {
                    let weight = mixture.logWeights[i] + part.logNormalization
                    laws.append(part)
                    logs.append(weight)
                    z = ProbabilityMath.logAdd(z, weight)
                }
            }
            if laws.isEmpty { return nil }
            conditional = try IntegerMixture(components: laws, logWeights: logs)
            left = .below
            right = .above
            logNormalization = min(0, z)
        } else {
            conditional = nil
            if let a, a > Int.min { left = try base.tails(at: a - 1) } else { left = .below }
            if let b { right = try base.tails(at: b) } else { right = .above }
            if a == nil && b == nil { _ = try base.tails(at: 0) }
            let z = try Self.mass(base, a, b, left, right)
            if z == -.infinity { return nil }
            guard z <= 1e-12 else { throw ProbabilityError.numerical("整數截斷區間機率") }
            logNormalization = min(0, z)
        }
    }

    private static func mass(
        _ law: any IntegerLaw, _ a: Int?, _ b: Int?, _ left: ProbabilityTails, _ right: ProbabilityTails
    ) throws -> Double {
        if let a, a == b { return try law.logProbability(of: a) }
        return try CompositeProbability.interval(left, right) {
            guard let a, let b, a <= b, UInt(bitPattern: b &- a) < 131_072 else {
                throw ProbabilityError.didNotConverge("整數窄區間質量和")
            }
            var total = -Double.infinity
            for k in a...b { total = try ProbabilityMath.logAdd(total, law.logProbability(of: k)) }
            return total
        }
    }

    public func logProbability(of k: Int) throws -> Double {
        if k < (lower ?? Int.min) || k > (upper ?? Int.max) { return -.infinity }
        if let conditional { return try conditional.logProbability(of: k) }
        return min(0, try base.logProbability(of: k) - logNormalization)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        if let lower, k < lower { return .below }
        if let upper, k >= upper { return .above }
        if let conditional { return try conditional.tails(at: k) }
        let t = try base.tails(at: k)
        if k == Int.max { return t }
        let l = try Self.mass(base, lower, k, left, t)
        let r = try Self.mass(base, k + 1, upper, t, right)
        return try CompositeProbability.tails(l - logNormalization, r - logNormalization)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        if let conditional { return try conditional.quantile(p, upperTail: upperTail) }
        let target = try CompositeTarget(p, upperTail: upperTail)
        return try target.integer(endpoint: { high in
            if (high ? upper : lower) == nil { return try base.quantile(high ? 1 : 0) }
            return try CompositeTarget.firstInteger { k in
                let t = try tails(at: k)
                return high ? t.logUpper > -.infinity : t.logLower == -.infinity
            }
        }, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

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
        if left.logLower == -.infinity && right.logUpper == -.infinity { return try base.moments() }
        // 除去非負分配的零時，一、二次原點動差均只需除以保留率。
        // 若兩項過於接近，改用中位數兩側的尾和計算，尤其是正值非常稀少的情形。
        if lower == 1, upper == nil, logNormalization > -5,
           try base.tails(at: -1).logLower == -.infinity {
            let original = try base.moments()
            guard let mean = original.mean else { return try .init(nil, nil) }
            let q = exp(logNormalization), adjusted = mean / q
            guard let variance = original.variance else { return try .init(adjusted, nil) }
            let first = variance / q
            let rest = first - exp(left.logLower + 2 * log(abs(adjusted)))
            if rest > first * max(1e-5, 64 * Double.ulpOfOne / relativeTolerance) {
                return try .init(adjusted, rest)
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
        try quantile(rng.uniform())
    }
}
