import Foundation
import StatSwiftDistributions
import Testing

@Suite("同秩、零差與部分排序")
struct ConditionalRankTests {
    typealias Ranks = ConditionalRankDistribution

    @Test("兩組各兩人、四個分數只含兩個值")
    func tied() throws {
        let rank = try Ranks.mannWhitney(first: [1, 1], second: [2, 2])
        #expect(rank.statistic == 0)
        #expect(rank.doubledDistribution.support == [0, 4, 8])
        let central = try rank.doubledDistribution.probability(of: 4)
        #expect(abs(central - 4.0 / 6) < 1e-15)
        #expect(abs(rank.doubledMinimumPValue - 1.0 / 3) < 1e-15)
        let constant = try Ranks.mannWhitney(first: [3], second: [3, 3, 3])
        #expect(constant.statistic == 1.5 && constant.doubledMinimumPValue == 1)
    }

    @Test("枚舉固定組數的全部標籤，逐一計算跨組勝負")
    func enumerateGroups() throws {
        let values = [1, 1, 2, 4, 4, 4, 5]
        for k in 1..<values.count {
            var counts = [Int: Int]()
            for mask in 0..<(1 << values.count) where mask.nonzeroBitCount == k {
                var u = 0
                for i in values.indices where mask & (1 << i) != 0 {
                    for j in values.indices where mask & (1 << j) == 0 {
                        u += values[i] > values[j] ? 2 : (values[i] == values[j] ? 1 : 0)
                    }
                }
                counts[u, default: 0] += 1
            }
            let sample = values.map { Double($0) }
            let rank = try Ranks.mannWhitney(first: Array(sample.prefix(k)), second: Array(sample.dropFirst(k)))
            let law = rank.doubledDistribution
            #expect(law.support == counts.keys.sorted())
            for (u, count) in counts {
                let mass = try law.probability(of: u)
                #expect(abs(mass - Double(count) / Double(counts.values.reduce(0, +))) < 3e-15)
            }
        }
    }

    @Test("去零與 Pratt，枚舉每種符號組合")
    func zeroRules() throws {
        let differences = [0.0, -1.0, 1.0, 2.0]
        for usePratt in [false, true] {
            let result = try Ranks.wilcoxonSignedRank(differences: differences, zeroRule: usePratt ? .pratt : .drop)
            #expect(result.statistic == (usePratt ? 6.5 : 4.5))
            let weights = usePratt ? [5, 5, 8] : [3, 3, 6]
            var counts = [Int: Int]()
            for mask in 0..<8 {
                var score = 0
                for j in weights.indices where mask & (1 << j) != 0 { score += weights[j] }
                counts[score, default: 0] += 1
            }
            #expect(result.doubledDistribution.support == counts.keys.sorted())
            for (k, count) in counts {
                let p = try result.doubledDistribution.probability(of: k)
                #expect(abs(p - Double(count) / 8) < 2e-15)
            }
        }
        let zeros = try Ranks.wilcoxonSignedRank(differences: [0, 0, 0], zeroRule: .pratt)
        #expect(zeros.doubledDistribution.support == [0])
        #expect(zeros.logUpperInclusive == 0 && zeros.logLowerInclusive == 0)
    }

    @Test("無同秩時與既有機率表一致")
    func noTies() throws {
        let a = try Ranks.wilcoxonSignedRank(differences: [1, 2, -3, -4, 5]).doubledDistribution
        let b = try DiscreteMassTable.wilcoxonSignedRank(size: 5)
        let c = try Ranks.mannWhitney(first: [3, 2, 5], second: [1, 4]).doubledDistribution
        let d = try DiscreteMassTable.mannWhitney(firstCount: 3, secondCount: 2)
        for (a, b) in [(a, b), (c, d)] {
            #expect(a.support == b.support.map { 2 * $0 })
            for t in b.support {
                let delta = try a.probability(of: 2 * t) - b.probability(of: t)
                #expect(abs(delta) < 2e-15)
            }
        }
        #expect(throws: ProbabilityError.self) { try Ranks.mannWhitney(first: [], second: [2]) }
        #expect(throws: ProbabilityError.self) { try Ranks.wilcoxonSignedRank(differences: [.nan]) }
    }

    @Test("部分排名為所有相容完整排列的機率總和")
    func partialRanking() throws {
        let model = try PlackettLuceDistribution(weights: [1, 2, 3, 4])
        let p = try model.probability(ofPrefix: [1, 2])
        let direct = try model.probability(of: [1, 2, 0, 3]) + model.probability(of: [1, 2, 3, 0])
        #expect(abs(p - direct) < 1e-15)
        let q = try model.probability(ofPrefix: [1, 2], among: [1, 2, 3])
        #expect(abs(q - 2.0 / 9 * 3 / 7) < 1e-15)
        let bt = try model.probability(ofWinner: 2, over: 1)
        let subset = try model.probability(ofPrefix: [2], among: [2, 1])
        #expect(abs(bt - 0.6) < 1e-15 && bt == subset)
        let unconstrained = try model.logProbability(ofPrefix: [])
        #expect(unconstrained == 0)
        let impossible = try model.logProbability(ofPrefix: [2, 2])
        #expect(impossible == -.infinity)
        #expect(throws: ProbabilityError.self) { try model.probability(ofWinner: 1, over: 1) }
        #expect(throws: ProbabilityError.self) { try model.probability(ofPrefix: [1], among: [1, 1]) }
        let extreme = try PlackettLuceDistribution(weights: [1e-300, 1e300])
        let rare = try extreme.logProbability(ofWinner: 0, over: 1)
        #expect(abs(rare + 600 * log(10.0)) < 1e-12)
    }
}
