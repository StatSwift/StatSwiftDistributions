import Foundation
import StatSwiftDistributions
import Testing

@Suite("組合分配的交叉驗證")
struct CompositionChecksTests {
    @Test("以三重枚舉驗證帶負格點與同值的整數次序統計量")
    func enumerateOrder() throws {
        let atoms = [-3, -1, 1, 3, 5]
        let counts = [1, 4, 6, 4, 1]
        let b = try AffineInteger(
            CountDistribution.binomial(trials: 4, probability: 0.5), location: 5, scale: -2)
        for rank in 1...3 {
            var mass = [Int: Int]()
            for i in atoms.indices {
                for j in atoms.indices {
                    for k in atoms.indices {
                        let point = [atoms[i], atoms[j], atoms[k]].sorted()[rank - 1]
                        mass[point, default: 0] += counts[i] * counts[j] * counts[k]
                    }
                }
            }
            let d = try IntegerOrderStatistic(b, rank: rank, sampleSize: 3)
            var cumulative = 0.0
            for x in -4...6 {
                let weight = Double(mass[x, default: 0]) / 4_096
                cumulative += weight
                #expect(abs(try d.probability(of: x) - weight) < 1e-13)
                #expect(abs(try d.cdf(x) - cumulative) < 1e-13)
                if weight > 0 {
                    #expect(try d.quantile(cumulative - weight / 2) == x)
                    #expect(try d.quantile(1 - cumulative + weight / 2, upperTail: true) == x)
                }
            }
        }
    }

    @Test("先混合再截斷按各成分保留率調整權重")
    func conditionalMixture() throws {
        let a = ContinuousDistribution.uniform(lower: -4, upper: 0)
        let b = ContinuousDistribution.uniform(lower: 0, upper: 2)
        let mixture = try ContinuousMixture(components: [a, b], weights: [1, 1])
        let d = try TruncatedContinuous(mixture, lower: -1, upper: 1)
        #expect(abs(d.logNormalization - log(0.375)) < 1e-13)
        #expect(abs(try d.cdf(0) - 1.0 / 3) < 1e-13)
        #expect(abs(try d.quantile(0.5) - 0.25) < 1e-13)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 1.0 / 6) < 1e-12)
        #expect(abs(try #require(m.variance) - 11.0 / 36) < 1e-12)
        let nested = try TruncatedContinuous(d, lower: -0.5, upper: 0.5)
        #expect(abs(try nested.cdf(0) - 1.0 / 3) < 1e-13)
        let e = try CensoredContinuous(mixture, lower: -1, upper: 1)
        #expect(abs(try e.probability(of: -1) - 0.375) < 1e-13)
        #expect(abs(try e.probability(of: 1) - 0.25) < 1e-13)
    }

    @Test("獨立極值與相同分配的首末次序統計量在兩個尾端相符")
    func compatibleExtrema() throws {
        let law = ContinuousDistribution.normal(mean: 1.5, sd: 2.5)
        let inputs = Array(repeating: law, count: 5)
        for maximum in [false, true] {
            let extremum = try maximum ? ContinuousExtremum(maximumOf: inputs) : ContinuousExtremum(minimumOf: inputs)
            let order = try ContinuousOrderStatistic(law, rank: maximum ? 5 : 1, sampleSize: 5)
            for x: Double in [-100, -30, -2, 1, 10, 30, 100] {
                let t = try extremum.tails(at: x), u = try order.tails(at: x)
                #expect(abs(t.logLower - u.logLower) < 1e-10)
                #expect(abs(t.logUpper - u.logUpper) < 1e-10)
                #expect(abs(try extremum.logDensity(at: x) - order.logDensity(at: x)) < 1e-10)
            }
        }
    }

    @Test("已知截斷後的分配族可直接計算動差，避免厚尾接近發散臨界值時的數值積分")
    func closedFormRetention() throws {
        let p = try TruncatedContinuous(ContinuousDistribution.pareto(minimum: 1, shape: 2.001), lower: 9)
        let v = try p.moments(relativeTolerance: 1e-11, maxEvaluations: 1)
        let expected = try ContinuousDistribution.pareto(minimum: 9, shape: 2.001).moments()
        #expect(v == expected)
        let e = try TruncatedContinuous(ContinuousDistribution.exponential(rate: 3), lower: 600)
        let m = try e.moments(relativeTolerance: 1e-11, maxEvaluations: 1)
        #expect(abs(try #require(m.mean) - (600 + 1.0 / 3)) < 1e-13)
        #expect(abs(try #require(m.variance) - 1.0 / 9) < 1e-14)
    }

    @Test("極小整數質量可通過次序統計量保留，母體量測值相同不會重複計算")
    func rareMiddleAtom() throws {
        let laws = [0, 1, 2].map { CountDistribution.binomial(trials: $0, probability: 1) }
        let base = try IntegerMixture(components: laws, logWeights: [0, -1_000, 0])
        let middle = try IntegerOrderStatistic(base, rank: 2, sampleSize: 3)
        // Beta(2,2) 在 1/2 的密度為 3/2，原子權重約為 exp(-1000)/2。
        #expect(abs(try middle.logProbability(of: 1) + 1_000 - log(0.75)) < 1e-11)
        let high = try IntegerExtremum(maximumOf: [base, base])
        #expect(abs(try high.logProbability(of: 1) + 1_000 + log(2.0)) < 1e-11)
    }
}
