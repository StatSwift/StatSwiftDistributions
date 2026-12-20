import Foundation

enum VectorCountMath {
    static func check(_ counts: [Int], dimension: Int) throws {
        guard counts.count == dimension else { throw ProbabilityError.invalidObservation("計數向量長度") }
    }

    static func total(_ population: [Int]) throws -> Int {
        var n = 0
        for k in population {
            guard k >= 0, k <= CountDistribution.largestCount - n else {
                throw ProbabilityError.invalidParameter("母體數量")
            }
            n += k
        }
        guard n > 0 else { throw ProbabilityError.invalidParameter("母體數量") }
        return n
    }

    static func observedTotal(_ counts: [Int]) throws -> Int {
        var n = 0
        for k in counts {
            guard k <= CountDistribution.largestCount - n else {
                throw ProbabilityError.invalidObservation("計數總和超過可精確表示的範圍")
            }
            n += k
        }
        return n
    }

    static func hasTotal(_ counts: [Int], _ n: Int) -> Bool {
        var left = n
        for k in counts {
            guard k >= 0, k <= left else { return false }
            left -= k
        }
        return left == 0
    }

    /// 把兩個貝他函數補上相同的機率冪次，再配合二項機率，避免大型組合數相消。
    static func betaBinomial(_ k: Int, _ n: Int, _ a: Double, _ b: Double) -> Double {
        if n == 0 { return 0 }
        let u = a + Double(k), v = b + Double(n-k)
        let ratio = ProbabilityMath.logRatio(u,v)
        let lp = -ProbabilityMath.softplus(-ratio), lq = -ProbabilityMath.softplus(ratio)
        let binomial = CountDistribution.binomialMass(k,n,logP: lp,logQ: lq)
        let prior = ProbabilityMath.betaFront(a,b,logX: lp,logY: lq)
        let posterior = ProbabilityMath.betaFront(u,v,logX: lp,logY: lq)
        return binomial + prior - posterior
    }

    static func checkedLogMass(_ x: Double) throws -> Double {
        guard x <= 1e-9 else { throw ProbabilityError.numerical("多元計數對數機率") }
        return min(0,x)
    }

    static func mixedCovariance(_ n: Int, _ p: [Double], _ c: [[Double]]) -> [[Double]] {
        let t = Double(n)
        return p.indices.map { i in
            p.indices.map { j in
                let multinomial = p[i] * ((i == j ? 1.0 : 0) - p[j])
                return t * (multinomial + (t - 1) * c[i][j])
            }
        }
    }
}

/// 先抽 Dirichlet 類別機率，再做固定次數的多項試驗。
public struct DirichletMultinomialDistribution: IntegerVectorLaw {
    public let trials: Int
    public let concentrations: [Double]
    private let proportions: DirichletDistribution

    public init(trials n: Int, concentrations: [Double]) throws {
        guard (0...(1 << 52)).contains(n) else { throw ProbabilityError.invalidParameter("試驗次數") }
        proportions = try DirichletDistribution(concentrations: concentrations)
        trials = n
        self.concentrations = concentrations
    }

    public var mean: [Double] { proportions.mean.map { $0 * Double(trials) } }
    public var covariance: [[Double]] {
        VectorCountMath.mixedCovariance(trials, proportions.mean, proportions.covariance)
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: concentrations.count)
        guard VectorCountMath.hasTotal(counts,trials) else { return -.infinity }
        return try Self.logMass(counts, concentrations)
    }

    static func logMass(_ counts: [Int], _ shapes: [Double]) throws -> Double {
        var sum = CompensatedSum(), remaining = CompensatedSum(shapes[0]), n = counts[0]
        for i in shapes.indices.dropFirst() {
            n += counts[i]
            sum.add(VectorCountMath.betaBinomial(counts[i], n, shapes[i], remaining.value))
            remaining.add(shapes[i])
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let p = try proportions.sample(using: &rng)
        return try rng.multinomial(trials: trials, probabilities: p)
    }
}

/// 廣義 Dirichlet 混合。依序給定前幾類的計數後，下一類服從貝他二項分配。
public struct GeneralizedDirichletMultinomialDistribution: IntegerVectorLaw {
    public let trials: Int
    public let proportions: GeneralizedDirichletDistribution

    public init(trials n: Int, alpha: [Double], beta: [Double]) throws {
        guard (0...(1 << 52)).contains(n) else { throw ProbabilityError.invalidParameter("試驗次數") }
        proportions = try GeneralizedDirichletDistribution(alpha: alpha, beta: beta)
        trials = n
    }

    public var mean: [Double] { proportions.mean.map { $0 * Double(trials) } }
    public var covariance: [[Double]] {
        VectorCountMath.mixedCovariance(trials, proportions.mean, proportions.covariance)
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: proportions.dimension)
        guard VectorCountMath.hasTotal(counts,trials) else { return -.infinity }
        var n = trials, sum = CompensatedSum()
        for i in proportions.alpha.indices {
            sum.add(VectorCountMath.betaBinomial(counts[i], n, proportions.alpha[i], proportions.beta[i]))
            n -= counts[i]
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var n = trials, counts = [Int]()
        for i in proportions.alpha.indices {
            let p = try rng.beta(alpha: proportions.alpha[i], beta: proportions.beta[i])
            let k = try rng.binomial(trials: n, probability: p, method: .knuth())
            counts.append(k)
            n -= k
        }
        return counts + [n]
    }
}
