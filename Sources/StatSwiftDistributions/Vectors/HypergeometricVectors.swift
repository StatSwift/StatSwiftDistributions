import Foundation

/// 固定母體各類數目，無放回抽出 draws 個物件後的計數。
public struct MultivariateHypergeometricDistribution: IntegerVectorLaw {
    public let population: [Int]
    public let draws: Int
    public let total: Int

    public init(population: [Int], draws: Int) throws {
        total = try VectorCountMath.total(population)
        guard (0...total).contains(draws) else { throw ProbabilityError.invalidParameter("無放回抽樣數") }
        self.population = population
        self.draws = draws
    }

    public var mean: [Double] { population.map { Double(draws) * (Double($0) / Double(total)) } }

    public var covariance: [[Double]] {
        let factor = total == 1 ? 0.0 : Double(total - draws) / Double(total - 1)
        let m = mean
        return m.indices.map { i in
            m.indices.map { j in
                let difference = i == j ? total - population[j] : -population[j]
                return m[i] * (Double(difference) / Double(total)) * factor
            }
        }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: population.count)
        guard VectorCountMath.hasTotal(counts,draws),
              counts.indices.allSatisfy({ counts[$0] <= population[$0] }) else { return -.infinity }
        var n = total, k = draws, sum = CompensatedSum()
        for i in population.indices.dropLast() where population[i] > 0 {
            let law = CountDistribution.hypergeometric(population: n, marked: population[i], draws: k)
            sum.add(try law.logProbability(of: counts[i]))
            n -= population[i]
            k -= counts[i]
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var n = total, k = draws, result = [Int](repeating: 0, count: population.count)
        for i in population.indices where k > 0 && population[i] > 0 {
            let law = CountDistribution.hypergeometric(population: n, marked: population[i], draws: k)
            result[i] = try law.sample(using: &rng)
            n -= population[i]
            k -= result[i]
        }
        return result
    }
}

/// 無放回抽到指定數目的標記物件時，已抽出的各類未標記物件數。
public struct MultivariateNegativeHypergeometricDistribution: IntegerVectorLaw {
    public let marked: Int
    public let unmarked: [Int]
    public let stopAfter: Int

    public init(marked: Int, unmarked: [Int], stopAfter: Int) throws {
        guard marked > 0, (1...marked).contains(stopAfter), !unmarked.isEmpty,
              unmarked.allSatisfy({ (0...(1 << 52)).contains($0) }) else {
            throw ProbabilityError.invalidParameter("標記物件數、未標記物件數或停止條件")
        }
        _ = try VectorCountMath.total([marked] + unmarked)
        self.marked = marked
        self.unmarked = unmarked
        self.stopAfter = stopAfter
    }

    private var p: Double { Double(stopAfter) / Double(marked + 1) }
    public var mean: [Double] { unmarked.map { Double($0) * p } }

    public var covariance: [[Double]] {
        let s = Double(marked + 1), q = Double(marked + 1 - stopAfter) / s
        let variance = p * q / (s + 1)
        return unmarked.indices.map { i in
            unmarked.indices.map { j in
                Double(unmarked[i]) * variance * (Double(unmarked[j]) + (i == j ? s : 0))
            }
        }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: unmarked.count)
        var a = Double(stopAfter), b = Double(marked + 1 - stopAfter), sum = CompensatedSum()
        for i in counts.indices {
            let n = unmarked[i], k = counts[i]
            guard (0...n).contains(k) else { return -.infinity }
            sum.add(VectorCountMath.betaBinomial(k,n,a,b))
            a += Double(k)
            b += Double(n - k)
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        // 為每件物件獨立抽一個均勻排序值，標記物件的第 r 個次序統計量為貝他分配。
        let threshold = try rng.beta(alpha: Double(stopAfter), beta: Double(marked + 1 - stopAfter))
        return try unmarked.map { try rng.binomial(trials: $0, probability: threshold, method: .knuth()) }
    }
}
