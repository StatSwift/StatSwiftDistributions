import Foundation

/// 各次試驗可有不同的類別機率。每列為一次試驗，回傳向量為各類計數。
public struct PoissonMultinomialDistribution: IntegerVectorLaw {
    public let probabilities: [[Double]]
    public var trials: Int { probabilities.count }
    public var dimension: Int { probabilities[0].count }
    private let samplers: [DiscreteSampler]

    public init(probabilities p: [[Double]]) throws {
        guard let first = p.first, p.allSatisfy({ $0.count == first.count }) else {
            throw ProbabilityError.invalidParameter("各次試驗的類別個數")
        }
        probabilities = try p.map { try MultinomialDistribution(trials: 1, probabilities: $0).probabilities }
        samplers = try probabilities.map { try DiscreteSampler(weights: $0) }
    }

    public var mean: [Double] {
        (0..<dimension).map { i in compensatedSum(probabilities.lazy.map { $0[i] }) }
    }

    public var covariance: [[Double]] {
        var result = VectorMath.diagonal(dimension,0)
        for i in result.indices {
            for j in 0...i {
                let delta = i == j ? 1.0 : 0
                let value = compensatedSum(probabilities.lazy.map { $0[i] * (delta - $0[j]) })
                result[i][j] = value
                result[j][i] = value
            }
        }
        return result
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: dimension)
        guard VectorCountMath.hasTotal(counts,trials) else { return -.infinity }
        // 最大的一類由總數決定。其餘類別的次數用混合進位編碼，僅保留不超過目標的係數。
        guard let skip = counts.indices.max(by: { counts[$0] < counts[$1] }) else { return -.infinity }
        var terms = [(index: Int, stride: Int, radix: Int)](), states = 1
        for i in counts.indices where i != skip && counts[i] > 0 {
            let radix = counts[i] + 1
            guard states <= 1_000_000 / radix else { throw ProbabilityError.numerical("卜瓦松多項係數表大小") }
            terms.append((i,states,radix))
            states *= radix
        }
        guard states <= 50_000_000 / (terms.count + 1) / trials else {
            throw ProbabilityError.numerical("卜瓦松多項係數遞推次數")
        }
        var coefficients = [Double](repeating: -.infinity, count: states)
        coefficients[0] = 0
        for row in probabilities {
            let base = log(row[skip]), weights = terms.map { log(row[$0.index]) }
            var next = [Double](repeating: -.infinity, count: states)
            for state in coefficients.indices where coefficients[state].isFinite {
                let mass = coefficients[state]
                next[state] = ProbabilityMath.logAdd(next[state],mass + base)
                for i in terms.indices where weights[i].isFinite {
                    let step = terms[i].stride, radix = terms[i].radix
                    if (state / step) % radix == radix - 1 { continue }
                    next[state+step] = ProbabilityMath.logAdd(next[state+step],mass + weights[i])
                }
            }
            coefficients = next
        }
        return try VectorCountMath.checkedLogMass(coefficients[states-1])
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var result = [Int](repeating: 0, count: dimension)
        for sampler in samplers { result[sampler.sample(using: &rng)] += 1 }
        return result
    }
}

/// 各座標由獨立的卜瓦松計數加上同一個共用計數而成。
public struct MultivariatePoissonDistribution: IntegerVectorLaw {
    public let rates: [Double]
    public let sharedRate: Double

    public init(rates: [Double], sharedRate: Double) throws {
        guard !rates.isEmpty, sharedRate >= 0, sharedRate.isFinite,
              rates.allSatisfy({ $0 >= 0 && ($0 + sharedRate).isFinite }) else {
            throw ProbabilityError.invalidParameter("多元卜瓦松速率")
        }
        self.rates = rates
        self.sharedRate = sharedRate
    }

    public var mean: [Double] { rates.map { $0 + sharedRate } }
    public var covariance: [[Double]] {
        rates.indices.map { i in rates.indices.map { j in sharedRate + (i == j ? rates[i] : 0) } }
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: rates.count)
        guard let limit = counts.min(), limit >= 0 else { return -.infinity }
        guard counts.allSatisfy({ $0 <= CountDistribution.largestCount }) else {
            throw ProbabilityError.invalidObservation("卜瓦松計數超過可精確表示的範圍")
        }
        func logTerm(_ k: Int) throws -> Double {
            var sum = CompensatedSum(try CountDistribution.poisson(rate: sharedRate).logProbability(of: k))
            for i in counts.indices {
                let value = try CountDistribution.poisson(rate: rates[i]).logProbability(of: counts[i] - k)
                if value == -.infinity { return -.infinity }
                sum.add(value)
            }
            return try VectorCountMath.checkedLogMass(sum.value)
        }
        if sharedRate == 0 || limit == 0 { return try logTerm(0) }
        if let fixed = rates.firstIndex(of: 0) {
            return counts[fixed] > limit ? -.infinity : try logTerm(counts[fixed])
        }
        // 共用次數 k 的相鄰項比值單調遞減。先找最大項，再用幾何級數界限決定何時停止。
        func logRatio(_ k: Int) -> Double {
            var value = CompensatedSum(ProbabilityMath.logRatio(sharedRate,Double(k+1)))
            for i in counts.indices { value.add(ProbabilityMath.logRatio(Double(counts[i] - k),rates[i])) }
            return value.value
        }
        var low = 0, high = limit
        while low < high {
            let mid = low + (high - low) / 2
            if logRatio(mid) > 0 { low = mid + 1 } else { high = mid }
        }
        let mode = low, peak = try logTerm(mode)
        var sum = CompensatedSum(1)
        for direction in [-1,1] {
            var k = mode, term = 0.0, steps = 0
            while direction == 1 ? k < limit : k > 0 {
                let ratio = direction == 1 ? logRatio(k) : -logRatio(k-1)
                term += ratio
                if ratio < 0 && term < log(Double.ulpOfOne) + RandomMath.logComplement(ratio) { break }
                guard steps < 100_000 else { throw ProbabilityError.didNotConverge("共用卜瓦松計數") }
                sum.add(exp(term))
                k += direction
                steps += 1
            }
        }
        return try VectorCountMath.checkedLogMass(peak + log(sum.value))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let common = try rng.poisson(rate: sharedRate)
        return try rates.map { try common + rng.poisson(rate: $0) }
    }
}
