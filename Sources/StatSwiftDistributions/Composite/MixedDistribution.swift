import Foundation

/// 帶原子的實數分配。單點質量與連續部分的密度使用不同的量度。
public protocol MixedLaw: Sendable {
    func logProbability(of x: Double) throws -> Double
    func logProbability(after lower: Double, through upper: Double) throws -> Double
    func logDensity(at x: Double) throws -> Double
    func tails(at x: Double) throws -> ProbabilityTails
    func quantile(_ p: Double, upperTail: Bool) throws -> Double
    func moments() throws -> DistributionMoments
    func sample(using rng: inout SimulationRNG) throws -> Double
}

extension MixedLaw {
    public func probability(of x: Double) throws -> Double { exp(try logProbability(of: x)) }
    public func density(at x: Double) throws -> Double { exp(try logDensity(at: x)) }
    public func cdf(_ x: Double) throws -> Double { try tails(at: x).lower }
    public func quantile(_ p: Double) throws -> Double { try quantile(p, upperTail: false) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [Double] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    /// 精確觀測落在原子時使用質量，其餘用連續密度。比較模型時須採用相同的原子集合。
    public func logLikelihood(_ observations: some Sequence<Double>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: exactLogValue)
    }

    func exactLogValue(_ x: Double) throws -> Double {
        let point = try logProbability(of: x)
        return point == -.infinity ? try logDensity(at: x) : point
    }
}

/// 可同時容納多個原子、連續成分與已設限觀測的有限混合。
public struct MixedDistribution: MixedLaw {
    public enum Component: Sendable {
        case atom(Double)
        case continuous(any ContinuousLaw)
        case mixed(any MixedLaw)

        fileprivate func endpoint(high: Bool) throws -> Double {
            switch self {
            case .atom(let x):
                guard x.isFinite else { throw ProbabilityError.invalidParameter("原子位置") }
                return x
            case .continuous(let d): return try d.quantile(high ? 1 : 0)
            case .mixed(let d): return try d.quantile(high ? 1 : 0)
            }
        }

        fileprivate func logMass(_ x: Double) throws -> Double {
            switch self {
            case .atom(let point): return x == point ? 0 : -.infinity
            case .continuous: return -.infinity
            case .mixed(let d): return try d.logProbability(of: x)
            }
        }

        fileprivate func logDensity(_ x: Double) throws -> Double {
            switch self {
            case .atom: return -.infinity
            case .continuous(let d): return try d.logDensity(at: x)
            case .mixed(let d): return try d.logDensity(at: x)
            }
        }
    }

    public let components: [Component]
    private let weights: MixtureWeights
    public var logWeights: [Double] { weights.logs }

    public init(components: [Component], weights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, weights: weights))
    }

    public init(components: [Component], logWeights: [Double]) throws {
        try self.init(components, MixtureWeights(count: components.count, logWeights: logWeights))
    }

    private init(_ components: [Component], _ weights: MixtureWeights) throws {
        for i in weights.active { _ = try components[i].endpoint(high: false) }
        self.components = components
        self.weights = weights
    }

    /// 以指定機率取單一原子，剩餘機率來自連續分配。
    public static func spikeAndSlab(
        spike: Double = 0, probability: Double, slab: any ContinuousLaw
    ) throws -> Self {
        try CompositeProbability.parameter(probability)
        guard spike.isFinite else { throw ProbabilityError.invalidParameter("原子位置") }
        return try Self(components: [.atom(spike), .continuous(slab)],
                        logWeights: [log(probability), log1p(-probability)])
    }

    public func logProbability(of x: Double) throws -> Double {
        try CompositeProbability.check(x)
        return min(0, try weights.logarithm { try components[$0].logMass(x) })
    }

    public func logProbability(after lower: Double, through upper: Double) throws -> Double {
        guard lower <= upper else { throw ProbabilityError.invalidObservation("區間界限") }
        return min(0, try weights.logarithm { i in
            switch components[i] {
            case .atom(let point): return lower < point && point <= upper ? 0 : -.infinity
            case .continuous(let d): return try d.logProbability(after: lower, through: upper)
            case .mixed(let d): return try d.logProbability(after: lower, through: upper)
            }
        })
    }

    /// 包含各連續成分的混合權重。在原子位置仍可個別查詢連續部分的密度。
    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        return try weights.logarithm { try components[$0].logDensity(x) }
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        return try weights.tails { i in
            switch components[i] {
            case .atom(let point): return x < point ? .below : .above
            case .continuous(let d): return try d.tails(at: x)
            case .mixed(let d): return try d.tails(at: x)
            }
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let target = try CompositeTarget(p, upperTail: upperTail)
        var lower = Double.infinity, upper = -Double.infinity
        for i in weights.active {
            lower = min(lower, try components[i].endpoint(high: false))
            upper = max(upper, try components[i].endpoint(high: true))
        }
        return try target.real(lower: lower, upper: upper, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments {
        try weights.moments { i in
            switch components[i] {
            case .atom(let point): return try .init(point, 0)
            case .continuous(let d): return try d.moments()
            case .mixed(let d): return try d.moments()
            }
        }
    }

    public func componentProbabilities(at x: Double) throws -> [Double] {
        let isAtom = try logProbability(of: x) > -.infinity
        return try weights.posterior { i in
            try isAtom ? components[i].logMass(x) : components[i].logDensity(x)
        }
    }

    public func sampleWithComponent(using rng: inout SimulationRNG) throws -> (component: Int, value: Double) {
        let i = weights.sampler.sample(using: &rng)
        switch components[i] {
        case .atom(let point): return (i, point)
        case .continuous(let d): return (i, try d.sample(using: &rng))
        case .mixed(let d): return (i, try d.sample(using: &rng))
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try sampleWithComponent(using: &rng).value
    }
}
