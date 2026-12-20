import Foundation
import StatSwiftDistributions
import Testing

@Suite("相依試驗、極端游程與無母數檢定")
struct SequenceTableTests {
    typealias T = DiscreteMassTable

    private func check(_ d: T, weights: [Double], first: Int = 0) throws {
        let total = weights.reduce(0, +)
        for i in weights.indices {
            let p = try d.probability(of: first + i)
            #expect(abs(p - weights[i] / total) < 1e-13)
        }
        try checkIntegerDraws(d)
    }

    @Test("離散三角與 Conway–Maxwell–二項的正規化")
    func finite() throws {
        try check(T.triangular(lower: -2, mode: 0, upper: 2), weights: [1, 2, 3, 2, 1], first: -2)
        try check(T.triangular(lower: .max - 2, mode: .max, upper: .max), weights: [1, 2, 3], first: .max - 2)
        try check(T.conwayMaxwellBinomial(trials: 4, probability: 0.5, dispersion: 2),
                  weights: [1, 16, 36, 16, 1])
        let ordinary = CountDistribution.binomial(trials: 12, probability: 0.23)
        let cmp = try T.conwayMaxwellBinomial(trials: 12, probability: 0.23, dispersion: 1)
        for i in 0...12 { #expect(abs(try ordinary.cdf(i) - cmp.cdf(i)) < 1e-13) }
    }

    @Test("逐一列舉 256 個二元序列，計算馬可夫試驗、最長連續成功及重疊樣式")
    func enumerate() throws {
        var markov = [Double](repeating: 0, count: 9), longest = markov, pattern = markov
        for mask in 0..<256 {
            let bits = (0..<8).map { mask & (1 << $0) != 0 }
            var markovMass = 1.0, independent = 1.0, run = 0, maximum = 0, occurrences = 0
            for i in 0..<8 {
                let chance = i == 0 ? 0.3 : (bits[i - 1] ? 0.75 : 0.2)
                markovMass *= bits[i] ? chance : 1 - chance
                independent *= bits[i] ? 0.4 : 0.6
                run = bits[i] ? run + 1 : 0
                maximum = max(maximum, run)
                if i >= 2 && bits[i] && !bits[i - 1] && bits[i - 2] { occurrences += 1 }
            }
            markov[mask.nonzeroBitCount] += markovMass
            longest[maximum] += independent
            pattern[occurrences] += independent
        }
        try check(T.markovBinomial(trials: 8, initialProbability: 0.3, successAfterFailure: 0.2,
                                   successAfterSuccess: 0.75), weights: markov)
        try check(T.longestSuccessRun(trials: 8, probability: 0.4), weights: longest)
        try check(T.patternCount([true, false, true], trials: 8, probability: 0.4), weights: pattern)
        try check(T.patternCount([true, true], trials: 5, probability: 1), weights: [0, 0, 0, 0, 1])
        try check(T.longestSuccessRun(trials: 0, probability: 0.5), weights: [1])
    }

    @Test("逐一列舉無同秩時的 Spearman 平方秩差以及兩樣本 Kolmogorov–Smirnov 統計量")
    func permutations() throws {
        var distance = [Double](repeating: 0, count: 41), supremum = [Double](repeating: 0, count: 13)
        func visit(_ i: Int, _ rest: [Int], _ total: Int) {
            if rest.isEmpty { distance[total] += 1 }
            for v in rest { visit(i + 1, rest.filter { $0 != v }, total + (i - v) * (i - v)) }
        }
        visit(0, Array(0..<5), 0)
        for mask in 0..<128 where mask.nonzeroBitCount == 3 {
            var delta = 0, largest = 0
            for i in 0..<7 {
                delta += (mask & (1 << i) == 0) ? -3 : 4
                largest = max(largest, abs(delta))
            }
            supremum[largest] += 1
        }
        try check(T.spearmanSquaredDistance(size: 5), weights: distance)
        try check(T.kolmogorovSmirnov(firstCount: 3, secondCount: 4), weights: supremum)
    }

    @Test("拒絕無效或超出工作量上限的資料")
    func invalid() {
        #expect(throws: ProbabilityError.self) { try T.triangular(lower: .min, mode: 0, upper: .max) }
        #expect(throws: ProbabilityError.self) { try T.conwayMaxwellBinomial(trials: .max, probability: 1, dispersion: 2) }
        #expect(throws: ProbabilityError.self) { try T.markovBinomial(trials: -1, initialProbability: 0.1,
                                                                      successAfterFailure: 0.5, successAfterSuccess: 0.3) }
        #expect(throws: ProbabilityError.self) { try T.longestSuccessRun(trials: .max, probability: 0.3) }
        #expect(throws: ProbabilityError.self) { try T.patternCount([], trials: 10, probability: 0.3) }
        #expect(throws: ProbabilityError.self) { try T.spearmanSquaredDistance(size: .max) }
        #expect(throws: ProbabilityError.self) { try T.kolmogorovSmirnov(firstCount: .max, secondCount: .min) }
    }
}
