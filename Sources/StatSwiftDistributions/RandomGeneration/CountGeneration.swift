import Foundation

public enum BinomialGenerationMethod: Sendable {
    case bernoulli
    case inversion
    case knuth(cutoff: Int = 16)
}

public enum HypergeometricGenerationMethod: Sendable {
    case urn
    case inversion
}

public enum LogarithmicSeriesMethod: Sendable {
    case geometricMixture
    case inversion
}

extension SimulationRNG {
    /// 保留原本兩參數方法的伯努利序列，另提供 A.11 與查表反函數法。
    public mutating func binomial(
        trials: Int, probability p: Double, method: BinomialGenerationMethod
    ) throws -> Int {
        guard trials >= 0 else { throw SimulationError.invalidTrialCount }
        guard (0...1).contains(p) else { throw SimulationError.invalidProbability }
        if case let .knuth(cutoff) = method, cutoff < 0 { throw SimulationError.invalidTrialCount }
        if p == 0 || trials == 0 { return 0 }
        if p == 1 { return trials }
        switch method {
        case .bernoulli:
            return try binomial(trials: trials, probability: p)
        case .inversion:
            return try DiscreteSampler.binomial(trials: trials, probability: p).sample(using: &self)
        case let .knuth(cutoff):
            guard trials <= 1 << 52 else { throw RandomGenerationError.unsupportedMagnitude }
            var remaining = trials, successes = 0, theta = p
            while remaining > cutoff && theta > 0 && theta < 1 {
                let i = min(remaining, 1 + Int(Double(remaining) * theta))
                let pivot = try beta(alpha: Double(i), beta: Double(remaining + 1 - i))
                // theta 小於第 i 個次序統計量時，只有前 i−1 個值可能落在其左側。
                if theta < pivot {
                    theta /= pivot
                    remaining = i - 1
                } else {
                    successes += i
                    theta = (theta - pivot) / (1 - pivot)
                    remaining -= i
                }
            }
            return try successes + binomial(trials: remaining, probability: theta)
        }
    }

    /// 附錄 A.11。給定前面各類計數後，下一類為剩餘試驗的條件二項分布。
    public mutating func multinomial(trials: Int, probabilities: [Double]) throws -> [Int] {
        guard trials >= 0 else { throw SimulationError.invalidTrialCount }
        guard !probabilities.isEmpty, probabilities.allSatisfy({ (0...1).contains($0) }),
              abs(compensatedSum(probabilities) - 1) <= 1e-12 else { throw SimulationError.invalidProbability }
        var suffix = probabilities
        for i in probabilities.indices.dropLast().reversed() { suffix[i] += suffix[i + 1] }
        var left = trials
        var counts = [Int](repeating: 0, count: probabilities.count)
        for i in probabilities.indices where probabilities[i] > 0 && left > 0 {
            let p = probabilities[i] / suffix[i]
            counts[i] = try binomial(trials: left, probability: p, method: .knuth())
            left -= counts[i]
        }
        return counts
    }

    /// 附錄 A.13。達到指定成功次數前累積的失敗次數。Γ 的速率為 p/(1−p)。
    public mutating func negativeBinomial(successes: Int, probability p: Double) throws -> Int {
        guard successes > 0 else { throw SimulationError.invalidTrialCount }
        guard p > 0 && p <= 1 else { throw SimulationError.invalidProbability }
        if p == 1 { return 0 }
        let logRate = try logUnitGamma(Double(successes)) + log1p(-p) - log(p)
        return try poisson(rate: RandomMath.finite(exp(logRate)))
    }

    /// 第一次成功前的失敗次數，支撐集從 0 起算。
    public mutating func geometric(probability p: Double) throws -> Int {
        guard p > 0 && p <= 1 else { throw SimulationError.invalidProbability }
        if p == 1 { return 0 }
        guard let count = Int(exactly: floor(log(uniform()) / log1p(-p))) else {
            throw SimulationError.numericalOverflow
        }
        return count
    }

    /// 習題 2.2、2.12。P(X=k) = −(1−p)^k / (k log p)，k 從 1 起算。
    public mutating func logarithmicSeries(
        probability p: Double, method: LogarithmicSeriesMethod = .geometricMixture,
        maxAttempts: Int = 100_000
    ) throws -> Int {
        guard p > 0 && p < 1 else { throw SimulationError.invalidProbability }
        try RandomMath.checkAttempts(maxAttempts)
        switch method {
        case .geometricMixture:
            // 條件成功機率為 p^U，計入第一次成功的試驗。
            let logFailure = RandomMath.logComplement(uniform() * log(p))
            guard let failures = Int(exactly: floor(log(uniform()) / logFailure)), failures < Int.max else {
                throw SimulationError.numericalOverflow
            }
            return 1 + failures
        case .inversion:
            var mass = -(1 - p) / log(p)
            var residual = uniform()
            for k in 1...maxAttempts {
                if residual <= mass { return k }
                residual -= mass
                mass *= (1 - p) * Double(k) / (Double(k) + 1)
            }
            throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
        }
    }

    /// 附錄 A.14。直接輸入母體中的成功個數，避免 pN 的浮點捨入。
    public mutating func hypergeometric(
        population: Int, successes: Int, draws: Int, method: HypergeometricGenerationMethod = .urn
    ) throws -> Int {
        guard population > 0, (0...population).contains(successes), (0...population).contains(draws) else {
            throw RandomGenerationError.invalidPopulation
        }
        if method == .inversion {
            let table = try DiscreteSampler.hypergeometric(population: population, successes: successes, draws: draws)
            return table.lower + table.sampler.sample(using: &self)
        }
        // 抽樣及標記可交換，也可取補集。至多抽 min(n,N−n,K,N−K) 次。
        let complementDraws = draws > population - draws
        let complementLabels = successes > population - successes
        let n = min(draws, population - draws), k = min(successes, population - successes)
        var available = max(n, k), selected = 0
        for index in 0..<min(n, k) {
            if try integer(lessThan: population - index) < available {
                available -= 1
                selected += 1
            }
        }
        let marked = complementLabels ? n - selected : selected
        return complementDraws ? successes - marked : marked
    }
}

extension DiscreteSampler {
    /// 有限支撐集由相鄰機率比建立表格，重複抽樣時可共用。
    public static func binomial(trials: Int, probability p: Double) throws -> Self {
        guard trials >= 0 else { throw SimulationError.invalidTrialCount }
        guard (0...1).contains(p) else { throw SimulationError.invalidProbability }
        guard trials <= 1_000_000 else { throw RandomGenerationError.unsupportedMagnitude }
        if p == 0 || p == 1 {
            var weights = [Double](repeating: 0, count: trials + 1)
            weights[p == 0 ? 0 : trials] = 1
            return try .init(weights: weights)
        }
        let odds = log(p) - log1p(-p)
        var logs = [0.0]
        for x in 0..<trials {
            let ratio = log(Double(trials - x)) - log(Double(x + 1)) + odds
            logs.append(logs[x] + ratio)
        }
        return try .init(logWeights: logs)
    }

    /// 計數值 = lower + 抽得的索引。當抽樣數大於母體失敗數時 lower 大於零。
    public static func hypergeometric(
        population: Int, successes: Int, draws: Int
    ) throws -> (lower: Int, sampler: Self) {
        guard population > 0, (0...population).contains(successes), (0...population).contains(draws) else {
            throw RandomGenerationError.invalidPopulation
        }
        let failures = population - successes
        let lower = max(0, draws - failures), upper = min(successes, draws)
        guard upper - lower <= 1_000_000 else { throw RandomGenerationError.unsupportedMagnitude }
        var logs = [0.0]
        for x in lower..<upper {
            let numerator = Double(successes - x) * Double(draws - x)
            let denominator = Double(x + 1) * Double(failures - (draws - x) + 1)
            logs.append(logs[x - lower] + log(numerator / denominator))
        }
        return try (lower, .init(logWeights: logs))
    }
}
