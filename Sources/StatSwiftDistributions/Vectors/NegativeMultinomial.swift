import Foundation

/// 達成 r 次成功前各類失敗的次數。r 為正實數時由伽瑪混合延伸。
public struct NegativeMultinomialDistribution: IntegerVectorLaw {
    public let successes: Double
    public let successProbability: Double
    public let failureProbabilities: [Double]

    public init(successes r: Double, successProbability p: Double, failureProbabilities q: [Double]) throws {
        try ProbabilityMath.positive(r, p)
        guard !q.isEmpty else { throw ProbabilityError.invalidParameter("失敗類別") }
        let all = try MultinomialDistribution(trials: 1, probabilities: [p] + q).probabilities
        successes = r
        successProbability = all[0]
        failureProbabilities = Array(all.dropFirst())
    }

    public var mean: [Double] { failureProbabilities.map { successes * $0 / successProbability } }
    public var covariance: [[Double]] {
        let m = mean
        return m.indices.map { i in
            m.indices.map { j in m[i] * ((i == j ? 1.0 : 0) + failureProbabilities[j] / successProbability) }
        }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: failureProbabilities.count)
        guard counts.allSatisfy({ $0 >= 0 }) else { return -.infinity }
        _ = try VectorCountMath.observedTotal(counts)
        var n = successes, p = CompensatedSum(successProbability), sum = CompensatedSum()
        // 每步只加入一種失敗，條件於已知的類別計數時為負二項。
        for i in counts.indices {
            let q = failureProbabilities[i], k = Double(counts[i])
            if q == 0 {
                if k > 0 { return -.infinity }
                continue
            }
            let ratio = ProbabilityMath.logRatio(q,p.value)
            let lp = -ProbabilityMath.softplus(ratio), lq = -ProbabilityMath.softplus(-ratio)
            let term = k == 0 ? n * lp : ProbabilityMath.betaFront(n,k,logX: lp,logY: lq) - log(k)
            if term == -.infinity { return -.infinity }
            sum.add(term)
            n += k
            p.add(q)
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let scale = try rng.logUnitGamma(successes) - log(successProbability)
        return try failureProbabilities.map { p in
            if p == 0 { return 0 }
            return try rng.poisson(rate: RandomMath.finite(exp(scale + log(p))))
        }
    }
}

/// 先抽含成功類別的 Dirichlet 機率，再抽負多項計數。
public struct DirichletNegativeMultinomialDistribution: IntegerVectorLaw {
    public let successes: Double
    public let successConcentration: Double
    public let failureConcentrations: [Double]
    private let failureTotal: Double

    public init(successes r: Double, successConcentration a: Double, failureConcentrations b: [Double]) throws {
        try ProbabilityMath.positive(r, a)
        guard !b.isEmpty, b.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("失敗類別形狀")
        }
        failureTotal = compensatedSum(b)
        try ProbabilityMath.positive(a + failureTotal + r)
        successes = r
        successConcentration = a
        failureConcentrations = b
    }

    public var mean: [Double]? {
        if successConcentration <= 1 { return nil }
        return failureConcentrations.map { successes * $0 / (successConcentration - 1) }
    }

    public var covariance: [[Double]]? {
        guard successConcentration > 2, let m = mean else { return nil }
        let u = successConcentration - 1
        let inflation = (successes + u) / (u - 1)
        return m.indices.map { i in
            m.indices.map { j in m[i] * inflation * ((i == j ? 1.0 : 0) + failureConcentrations[j] / u) }
        }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: failureConcentrations.count)
        guard counts.allSatisfy({ $0 >= 0 }) else { return -.infinity }
        let k = Double(try VectorCountMath.observedTotal(counts))
        let a = successConcentration, b = failureTotal, r = successes
        let ratio = ProbabilityMath.logRatio(a + r, b + k)
        let lp = -ProbabilityMath.softplus(-ratio), lq = -ProbabilityMath.softplus(ratio)
        let nb = k == 0 ? r * lp : ProbabilityMath.betaFront(r,k,logX: lp,logY: lq) - log(k)
        let marginal = nb + ProbabilityMath.betaFront(a,b,logX: lp,logY: lq)
            - ProbabilityMath.betaFront(a + r,b + k,logX: lp,logY: lq)
        // 失敗的總數固定後，各失敗類別為 Dirichlet–多項。
        let conditional = try DirichletMultinomialDistribution.logMass(counts,failureConcentrations)
        return try VectorCountMath.checkedLogMass(marginal + conditional)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let common = try rng.logUnitGamma(successes) - rng.logUnitGamma(successConcentration)
        return try failureConcentrations.map { a in
            let rate = try RandomMath.finite(exp(common + rng.logUnitGamma(a)))
            return try rng.poisson(rate: rate)
        }
    }
}
