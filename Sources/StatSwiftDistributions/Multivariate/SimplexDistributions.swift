import Foundation

/// 單純形上的 Dirichlet 分配。密度以最後一個座標消去後的勒貝格測度為準。
public struct DirichletDistribution: Sendable, Equatable {
    public let concentrations: [Double]
    public let total: Double
    private let normalizer: Double

    public init(concentrations a: [Double]) throws {
        guard a.count >= 2, a.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("Dirichlet 形狀")
        }
        var norm = CompensatedSum(), sum = CompensatedSum(a[0])
        for b in a.dropFirst() {
            norm.add(DistributionFunctions.logBetaNormalizer(sum.value,b))
            sum.add(b)
        }
        guard sum.value.isFinite, norm.value.isFinite else { throw ProbabilityError.numerical("Dirichlet 正規化") }
        self.concentrations = a
        total = sum.value
        normalizer = norm.value
    }

    public var mean: [Double] { concentrations.map { $0 / total } }
    public var covariance: [[Double]] {
        let p = mean
        return p.indices.map { i in
            p.indices.map { j in p[i] * ((i == j ? 1.0 : 0.0) - p[j]) / (total + 1) }
        }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        guard x.count == concentrations.count, x.allSatisfy(\.isFinite) else {
            throw ProbabilityError.invalidObservation("比例向量")
        }
        guard x.allSatisfy({ (0...1).contains($0) }), abs(compensatedSum(x) - 1) <= 1e-12 else {
            return -.infinity
        }
        var sum = CompensatedSum(normalizer), divergent = false, zero = false
        for i in x.indices {
            let a = concentrations[i] - 1
            if x[i] > 0 { sum.add(a * log(x[i])) }
            else if a > 0 { zero = true }
            else if a < 0 { divergent = true }
        }
        if divergent && zero { throw ProbabilityError.invalidObservation("從不同方向接近此邊界會有不同極限") }
        if divergent { return .infinity }
        if zero { return -.infinity }
        guard sum.value.isFinite else { throw ProbabilityError.numerical("Dirichlet 對數密度") }
        return sum.value
    }

    public func density(at x: [Double]) throws -> Double { exp(try logDensity(at: x)) }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        try rng.dirichlet(concentrations: concentrations)
    }
}

public struct MultinomialDistribution: Sendable, Equatable {
    public let trials: Int
    public let probabilities: [Double]

    public init(trials n: Int, probabilities p: [Double]) throws {
        guard (0...CountDistribution.largestCount).contains(n), !p.isEmpty,
              p.allSatisfy({ (0...1).contains($0) }) else {
            throw ProbabilityError.invalidParameter("多項試驗數與機率")
        }
        let total = compensatedSum(p)
        guard abs(total - 1) <= 1e-12 else { throw ProbabilityError.invalidParameter("機率總和") }
        trials = n
        probabilities = p.map { $0 / total }
    }

    public var mean: [Double] { probabilities.map { Double(trials) * $0 } }
    public var covariance: [[Double]] {
        let p = probabilities
        return p.indices.map { i in
            p.indices.map { j in Double(trials) * p[i] * ((i == j ? 1.0 : 0.0) - p[j]) }
        }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        guard counts.count == probabilities.count else { throw ProbabilityError.invalidObservation("類別個數") }
        var remaining = trials
        for i in counts.indices {
            guard counts[i] >= 0, counts[i] <= remaining,
                  probabilities[i] > 0 || counts[i] == 0 else { return -.infinity }
            remaining -= counts[i]
        }
        guard remaining == 0 else { return -.infinity }
        // 將多項機率分解為條件二項機率。用比例兩側的對數，避免 1 − p 消掉極小類別。
        var total = CompensatedSum(), suffix = 0.0, n = 0
        for i in counts.indices.reversed() where probabilities[i] > 0 {
            let p = probabilities[i]
            if suffix > 0 {
                let logRatio = log(p) - log(suffix)
                let lp = CountDistribution.binomialMass(counts[i], n + counts[i],
                    logP: -ProbabilityMath.softplus(-logRatio), logQ: -ProbabilityMath.softplus(logRatio))
                total.add(lp)
            }
            n += counts[i]
            suffix += p
        }
        guard total.value.isFinite else { throw ProbabilityError.numerical("多項對數機率") }
        return min(0,total.value)
    }

    public func probability(of counts: [Int]) throws -> Double { exp(try logProbability(of: counts)) }
    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        try rng.multinomial(trials: trials, probabilities: probabilities)
    }
}
