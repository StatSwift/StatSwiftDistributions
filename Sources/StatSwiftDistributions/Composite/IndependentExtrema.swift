import Foundation

/// 最大值的下尾、最小值的上尾為各成分同側尾機率的乘積。
/// 另一側依「第一個超出門檻的成分」分割，保留極小的聯集機率。
private func extremaTails<L>(
    _ laws: [L], maximum: Bool, evaluate: (L) throws -> ProbabilityTails
) throws -> ProbabilityTails {
    var product = 0.0, union = -Double.infinity
    for law in laws {
        let t = try evaluate(law)
        union = ProbabilityMath.logAdd(union, product + (maximum ? t.logUpper : t.logLower))
        product += maximum ? t.logLower : t.logUpper
    }
    let t = try CompositeProbability.tails(product, union)
    return maximum ? t : t.reversed
}

/// 多個獨立連續變數的最小值或最大值，允許成分有不同分配。
public struct ContinuousExtremum: ContinuousLaw {
    public let components: [any ContinuousLaw]
    public let isMaximum: Bool
    private let lower: Double
    private let upper: Double

    public init(minimumOf components: [any ContinuousLaw]) throws {
        try self.init(components, maximum: false)
    }

    public init(maximumOf components: [any ContinuousLaw]) throws {
        try self.init(components, maximum: true)
    }

    private init(_ laws: [any ContinuousLaw], maximum: Bool) throws {
        guard !laws.isEmpty else { throw ProbabilityError.invalidParameter("極值成分數") }
        var l = maximum ? -Double.infinity : Double.infinity, h = l
        for law in laws {
            let a = try law.quantile(0), b = try law.quantile(1)
            l = maximum ? max(l, a) : min(l, a)
            h = maximum ? max(h, b) : min(h, b)
        }
        components = laws
        isMaximum = maximum
        lower = l
        upper = h
    }

    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        if !x.isFinite || x < lower || x > upper { return -.infinity }
        var product = 0.0, density = -Double.infinity
        for law in components {
            let t = try law.tails(at: x)
            let p = isMaximum ? t.logLower : t.logUpper
            let f = try law.logDensity(at: x)
            let a = density + p, b = product + f
            if a.isNaN || b.isNaN { return try boundaryDensity(at: x) }
            density = CompositeProbability.logSum(a, b)
            product += p
        }
        return density
    }

    private func boundaryDensity(at x: Double) throws -> Double {
        guard x == (isMaximum ? lower : upper) else { throw ProbabilityError.numerical("極值密度極限") }
        var exponent = 0.0, coefficient = 0.0
        for law in components {
            let t = try law.tails(at: x)
            let p = isMaximum ? t.logLower : t.logUpper
            if p.isFinite { coefficient += p }
            else {
                let power = try CompositeEndpointPower.of(law, lower: isMaximum)
                exponent += power.exponent
                coefficient += power.logCoefficient
            }
        }
        return try CompositeEndpointPower(exponent: exponent, logCoefficient: coefficient).logDensityLimit()
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        return try extremaTails(components, maximum: isMaximum) { try $0.tails(at: x) }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try CompositeTarget(p, upperTail: upperTail).real(lower: lower, upper: upper, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if components.count == 1 { return try components[0].moments() }
        let powers = components.compactMap(CompositeMomentOrder.tailPowers)
        var order = CompositeMomentOrder.both
        if powers.count == components.count {
            var joint = 0.0, union = Double.infinity
            for p in powers {
                joint += isMaximum ? p.left : p.right
                union = min(union, isMaximum ? p.right : p.left)
            }
            order = .power(min(joint, union))
        }
        return try plan.continuous(order: order, quantile: { try quantile($0) }, tails: tails(at:))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        var value = try components[0].sample(using: &rng)
        for law in components.dropFirst() {
            let x = try law.sample(using: &rng)
            value = isMaximum ? max(x, value) : min(x, value)
        }
        return value
    }
}

/// 多個獨立整數變數的最小值或最大值。以互斥事件合併質量，避免重複計算同值。
public struct IntegerExtremum: IntegerLaw {
    public let components: [any IntegerLaw]
    public let isMaximum: Bool

    public init(minimumOf components: [any IntegerLaw]) throws {
        try self.init(components, maximum: false)
    }

    public init(maximumOf components: [any IntegerLaw]) throws {
        try self.init(components, maximum: true)
    }

    private init(_ laws: [any IntegerLaw], maximum: Bool) throws {
        guard !laws.isEmpty else { throw ProbabilityError.invalidParameter("極值成分數") }
        for d in laws { _ = try d.tails(at: 0) }
        components = laws
        isMaximum = maximum
    }

    public func logProbability(of k: Int) throws -> Double {
        var product = 0.0, mass = -Double.infinity
        for law in components {
            let point = try law.logProbability(of: k)
            let strict: Double
            if isMaximum {
                strict = k == Int.min ? -.infinity : try law.tails(at: k - 1).logLower
            } else {
                strict = try law.tails(at: k).logUpper
            }
            let inclusive = ProbabilityMath.logAdd(strict, point)
            mass = ProbabilityMath.logAdd(mass + inclusive, product + point)
            product += strict
        }
        return min(0, mass)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        try extremaTails(components, maximum: isMaximum) { try $0.tails(at: k) }
    }

    private func endpoint(high: Bool) throws -> Int {
        var result: Int?
        for d in components {
            guard let value = try CompositeProbability.endpoint(d, high: high) else {
                if isMaximum == high { throw ProbabilityError.numerical("無窮分位數") }
                continue
            }
            if let current = result { result = isMaximum ? max(value, current) : min(value, current) }
            else { result = value }
        }
        guard let result else { throw ProbabilityError.numerical("無窮分位數") }
        return result
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        try CompositeTarget(p, upperTail: upperTail).integer(endpoint: endpoint(high:), tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments { try moments(relativeTolerance: 1e-9) }

    public func moments(relativeTolerance: Double, maxEvaluations: Int = 131_072) throws -> DistributionMoments {
        let plan = try CompositeMomentPlan(relativeTolerance, maxEvaluations)
        if components.count == 1 { return try components[0].moments() }
        return try plan.integer(self)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        var value = try components[0].sample(using: &rng)
        for law in components.dropFirst() {
            let x = try law.sample(using: &rng)
            value = isMaximum ? max(x, value) : min(x, value)
        }
        return value
    }
}
