import Foundation

/// 實數分配介面。每次抽樣只改變呼叫端傳入的亂數狀態。
public protocol ContinuousLaw: Sendable {
    func logDensity(at x: Double) throws -> Double
    func tails(at x: Double) throws -> ProbabilityTails
    func quantile(_ p: Double, upperTail: Bool) throws -> Double
    func moments() throws -> DistributionMoments
    func sample(using rng: inout SimulationRNG) throws -> Double
}

/// 整數分配的上尾為 P(X > k)，分位數採左連續廣義反函數。
public protocol IntegerLaw: Sendable {
    func logProbability(of k: Int) throws -> Double
    func tails(at k: Int) throws -> ProbabilityTails
    func quantile(_ p: Double, upperTail: Bool) throws -> Int
    func moments() throws -> DistributionMoments
    func sample(using rng: inout SimulationRNG) throws -> Int
}

extension ProbabilityMath {
    static func draws<T>(_ n: Int, draw: () throws -> T) throws -> [T] {
        guard n >= 0, n <= Int.max / MemoryLayout<T>.stride else {
            throw ProbabilityError.invalidParameter("樣本數")
        }
        var output: [T] = []
        for i in 0..<n {
            if i & 1023 == 0 { try Task.checkCancellation() }
            output.append(try draw())
        }
        return output
    }

    static func likelihood<S: Sequence>(_ sample: S, logValue: (S.Element) throws -> Double) throws -> Double {
        var sum = CompensatedSum(), infinite: Double?
        for x in sample {
            let v = try logValue(x)
            if v.isFinite { sum.add(v); continue }
            if v.isNaN || (infinite != nil && infinite != v) {
                throw ProbabilityError.numerical("概似中含相反的無窮項或非數值")
            }
            infinite = v
        }
        if let infinite { return infinite }
        guard sum.value.isFinite else { throw ProbabilityError.numerical("對數概似") }
        return sum.value
    }
}

extension ContinuousLaw {
    public func density(at x: Double) throws -> Double { exp(try logDensity(at: x)) }
    public func cdf(_ x: Double) throws -> Double { try tails(at: x).lower }
    public func quantile(_ p: Double) throws -> Double { try quantile(p, upperTail: false) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [Double] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<Double>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logDensity(at:))
    }
}

extension IntegerLaw {
    public func probability(of k: Int) throws -> Double { exp(try logProbability(of: k)) }
    public func cdf(_ k: Int) throws -> Double { try tails(at: k).lower }
    public func quantile(_ p: Double) throws -> Int { try quantile(p, upperTail: false) }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [Int] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<Int>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logProbability(of:))
    }
}

extension ContinuousDistribution: ContinuousLaw {
    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try validate()
        switch self {
        case .normal(let m,let s): return try rng.normal(mean: m, standardDeviation: s)
        case .gamma(let a,let b): return try rng.gamma(shape: a, rate: b)
        case .inverseGamma(let a,let b): return try rng.inverseGamma(shape: a, scale: b)
        case .beta(let a,let b): return try rng.beta(alpha: a, beta: b)
        case .studentT(let n,let m,let s): return try rng.studentT(degreesOfFreedom: n, location: m, scale: s)
        case .fisherF(let n,let d): return try rng.fisherF(numeratorDegreesOfFreedom: n, denominatorDegreesOfFreedom: d)
        case .chiSquare(let n,let nc):
            if nc == 0 { return try rng.chiSquared(degreesOfFreedom: n) }
            return try rng.noncentralChiSquared(degreesOfFreedom: n, noncentrality: nc)
        case .pareto(let m,let a): return try rng.pareto(shape: a, minimum: m)
        case .exponential(let r): return try rng.exponential(rate: r)
        case .uniform(let a,let b): return try rng.uniform(lower: a, upper: b)
        case .weibull: return try RandomMath.positive(quantile(rng.uniform(), upperTail: true))
        case .logNormal(let m,let s): return try rng.logNormal(logMean: m, logStandardDeviation: s)
        case .logistic(let m,let s): return try rng.logistic(location: m, scale: s)
        case .laplace(let m,let s): return try rng.laplace(location: m, scale: s)
        case .cauchy(let m,let s): return try rng.cauchy(location: m, scale: s)
        }
    }
}

extension CountDistribution: IntegerLaw {
    public func sample(using rng: inout SimulationRNG) throws -> Int {
        let support = try bounds()
        if support.0 == support.1 { return support.0 }
        switch self {
        case .binomial(let n,let p): return try rng.binomial(trials: n, probability: p, method: .knuth())
        case .poisson(let r): return try rng.poisson(rate: r)
        case .negativeBinomial(let r,let p):
            let logRate = try rng.logUnitGamma(r) + log1p(-p) - log(p)
            return try rng.poisson(rate: RandomMath.finite(exp(logRate)))
        case .hypergeometric(let n,let k,let m):
            if min(m, n - m, k, n - k) > 100_000 { return try quantile(rng.uniform()) }
            return try rng.hypergeometric(population: n, successes: k, draws: m)
        }
    }
}
