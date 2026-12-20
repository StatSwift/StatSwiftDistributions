import Foundation

/// 有限個連續分配的混合。權重只表示相對比例，成分可有不同型別。
public struct ContinuousMixture: ContinuousLaw {
    public let components: [any ContinuousLaw]
    let weights: MixtureWeights
    public var logWeights: [Double] { weights.logs }

    public init(components: [any ContinuousLaw], weights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, weights: weights))
    }

    public init(components: [any ContinuousLaw], logWeights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, logWeights: logWeights))
    }

    private init(_ components: [any ContinuousLaw], _ weights: MixtureWeights) throws {
        for i in weights.active { _ = try components[i].quantile(0) }
        self.components = components
        self.weights = weights
    }

    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        return try weights.logarithm { try components[$0].logDensity(at: x) }
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        return try weights.tails { try components[$0].tails(at: x) }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let target = try CompositeTarget(p, upperTail: upperTail)
        var lower = Double.infinity, upper = -Double.infinity
        for i in weights.active {
            lower = min(lower, try components[i].quantile(0))
            upper = max(upper, try components[i].quantile(1))
        }
        return try target.real(lower: lower, upper: upper, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments {
        try weights.moments { try components[$0].moments() }
    }

    /// 已知觀測值後，各成分的條件機率。回傳順序與原始成分相同。
    public func componentProbabilities(at x: Double) throws -> [Double] {
        try weights.posterior { try components[$0].logDensity(at: x) }
    }

    public func sampleWithComponent(using rng: inout SimulationRNG) throws -> (component: Int, value: Double) {
        let i = weights.sampler.sample(using: &rng)
        return (i, try components[i].sample(using: &rng))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try sampleWithComponent(using: &rng).value
    }
}

/// 有限個整數分配的混合。支撐集可包含負數與間隔。
public struct IntegerMixture: IntegerLaw {
    public let components: [any IntegerLaw]
    let weights: MixtureWeights
    public var logWeights: [Double] { weights.logs }

    public init(components: [any IntegerLaw], weights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, weights: weights))
    }

    public init(components: [any IntegerLaw], logWeights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, logWeights: logWeights))
    }

    private init(_ components: [any IntegerLaw], _ weights: MixtureWeights) throws {
        for i in weights.active { _ = try components[i].tails(at: 0) }
        self.components = components
        self.weights = weights
    }

    public func logProbability(of k: Int) throws -> Double {
        min(0, try weights.logarithm { try components[$0].logProbability(of: k) })
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        try weights.tails { try components[$0].tails(at: k) }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let target = try CompositeTarget(p, upperTail: upperTail)
        return try target.integer(endpoint: { high in
            var bound = high ? Int.min : Int.max
            for i in weights.active {
                let x = try components[i].quantile(high ? 1 : 0)
                bound = high ? max(x, bound) : min(x, bound)
            }
            return bound
        }, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments {
        try weights.moments { try components[$0].moments() }
    }

    public func componentProbabilities(at k: Int) throws -> [Double] {
        try weights.posterior { try components[$0].logProbability(of: k) }
    }

    public func sampleWithComponent(using rng: inout SimulationRNG) throws -> (component: Int, value: Int) {
        let i = weights.sampler.sample(using: &rng)
        return (i, try components[i].sample(using: &rng))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        try sampleWithComponent(using: &rng).value
    }
}
