import Foundation
import StatSwiftDistributions
import Testing

@Suite("計數分配與有限母體")
struct CountDistributionTests {
    @Test("附錄離散分配與 R 的 dbinom、dpois、dnbinom、dhyper 及上下尾對照")
    func countReference() throws {
        let rows: [(CountDistribution,Double,Double,Double,Int)] = [
            (.binomial(trials: 27, probability: 0.3), -4.191067307841431,
             -3.9024360184223155, -0.020399320305312482, 9),
            (.poisson(rate: 8.6), -3.936472859449669, -3.57224978311216956, -0.028494726299300929, 10),
            (.negativeBinomial(successes: 2.5, probability: 0.33), -2.09171763317766146,
             -0.88266532220898186, -0.53388760805890456, 6),
            (.hypergeometric(population: 22, marked: 9, draws: 12), -2.3764549415605005,
             -2.208119626741286, -0.11642946298525148, 6)
        ]
        for (d,point,l,u,q) in rows {
            let lp = try d.logProbability(of: 3), t = try d.tails(at: 3)
            #expect(abs(lp - point) < 1e-13, "\(d)")
            #expect(abs(t.logLower - l) < 1e-13, "\(d)")
            #expect(abs(t.logUpper - u) < 1e-13, "\(d)")
            let value = try d.quantile(0.7)
            #expect(value == q)
            let left = try d.cdf(q - 1), right = try d.cdf(q)
            #expect(left < 0.7 && right >= 0.7)
        }
    }

    @Test("小型母體逐一枚舉，成功數應為母體的標記總數")
    func exhaustiveHypergeometric() throws {
        for n in 1...8 {
            for marked in 0...n {
                for k in 0...n {
                    let d = CountDistribution.hypergeometric(population: n, marked: marked, draws: k)
                    var frequencies = [Int](repeating: 0, count: k + 1)
                    for subset in 0..<(1 << n) where subset.nonzeroBitCount == k {
                        frequencies[(subset & ((1 << marked) - 1)).nonzeroBitCount] += 1
                    }
                    let z = Double(frequencies.reduce(0,+))
                    var cdf = 0.0
                    for j in 0...k {
                        let actual = try d.probability(of: j), expected = Double(frequencies[j]) / z
                        cdf += expected
                        let cumulative = try d.cdf(j)
                        #expect(abs(actual - expected) < 2e-14)
                        #expect(abs(cumulative - cdf) < 2e-14)
                    }
                }
            }
        }
        let law = CountDistribution.hypergeometric(population: 15, marked: 10, draws: 10)
        let lp = try law.logProbability(of: 5), lower = try law.quantile(0)
        #expect(abs(lp + 2.477937980471907) < 1e-13)
        #expect(lower == 5)
    }

    @Test("負二項以達成指定成功次數前的失敗數為變數")
    func negativeBinomial() throws {
        let d = CountDistribution.negativeBinomial(successes: 3, probability: 0.4)
        let p = try d.probability(of: 2)
        #expect(abs(p - 6 * 0.064 * 0.36) < 1e-15)
        let all = try (0...250).map { try d.probability(of: $0) }
        #expect(abs(all.reduce(0,+) - 1) < 1e-13)
        let stats = try d.moments()
        #expect(abs(try #require(stats.mean) - 4.5) < 1e-14)
        #expect(abs(try #require(stats.variance) - 11.25) < 1e-14)
        #expect(throws: ProbabilityError.self) {
            try CountDistribution.negativeBinomial(successes: 3, probability: 0).cdf(9)
        }
    }

    @Test("十億次試驗的中心質量與極小右尾")
    func largeCount() throws {
        let b = try CountDistribution.binomial(trials: 1_000_000_000, probability: 0.5)
            .logProbability(of: 500_000_000)
        let p = try CountDistribution.poisson(rate: 1e9).logProbability(of: 1_000_000_000)
        #expect(abs(b + 10.587424271367933) < 2e-12)
        #expect(abs(p + 11.28057145176121) < 2e-12)
        let rare = try CountDistribution.binomial(trials: 100_000_000, probability: 1e-12).tails(at: 0)
        #expect(abs(rare.logUpper + 9.210390371559013) < 2e-11)
        let poisson = CountDistribution.poisson(rate: 1)
        let upper = try poisson.tails(at: 70).logUpper
        #expect(abs(upper + 235.68773991620216) < 1e-11)
        let q = try poisson.quantile(1e-18, upperTail: true)
        #expect(q == 19)
    }

    @Test("退化點質量、負值、無效參數及整數界限")
    func pointMass() throws {
        for d: CountDistribution in [.poisson(rate: 0), .binomial(trials: 3, probability: 0),
                                     .negativeBinomial(successes: 2, probability: 1)] {
            let p = try d.probability(of: 0), lower = try d.cdf(-1), q = try d.quantile(1)
            #expect(p == 1 && lower == 0 && q == 0)
        }
        let sure = CountDistribution.binomial(trials: 3, probability: 1)
        let q = try sure.quantile(0.3), n = try sure.probability(of: -1)
        #expect(q == 3 && n == 0)
        #expect(throws: ProbabilityError.self) { try CountDistribution.poisson(rate: 1).quantile(1) }
        #expect(throws: ProbabilityError.self) {
            try CountDistribution.hypergeometric(population: 5, marked: 6, draws: 1).cdf(-1)
        }
        #expect(throws: ProbabilityError.self) {
            try CountDistribution.binomial(trials: Int.max, probability: 0.2).tails(at: Int.max)
        }
        #expect(throws: ProbabilityError.self) { try CountDistribution.poisson(rate: -1).cdf(-1) }
    }
}
