import Foundation
import StatSwiftDistributions
import Testing

@Suite("仿射變換與零機率調整")
struct TransformationTests {
    private let poisson = CountDistribution.poisson(rate: 1.3)

    @Test("零膨脹與門檻模型的零質量、正值質量與動差對照 R")
    func zeroReference() throws {
        let inflated = try ZeroModifiedCount.zeroInflated(poisson, probability: 0.35)
        let hurdle = try ZeroModifiedCount.hurdle(poisson, probability: 0.35)
        let rows = [
            (inflated, 0.52714566547210817, 0.14968808732393149, 0.90712311790978017, 0.845, 1.229475),
            (hurdle, 0.35, 0.20576581339303820, 0.87232860322848138, 1.16156278983544325, 1.32236630189122173)
        ]
        for (d, p0, p2, f, mean, variance) in rows {
            #expect(try d.probability(of: -1) == 0)
            #expect(abs(try d.probability(of: 0) - p0) < 1e-14)
            #expect(abs(try d.probability(of: 2) - p2) < 1e-14)
            #expect(abs(try d.cdf(2) - f) < 1e-14)
            #expect(try d.quantile(0.31) == 0)
            let n = try d.quantile(1e-100, upperTail: true)
            #expect(try d.tails(at: n).upper <= 1e-100)
            #expect(try d.tails(at: n - 1).upper > 1e-100)
            let m = try d.moments()
            #expect(abs(try #require(m.mean) - mean) < 1e-13)
            #expect(abs(try #require(m.variance) - variance) < 1e-13)
            var a = SimulationRNG(seed: 41), b = a
            let samples = try d.sample(count: 4_000, using: &a)
            #expect(try samples == d.sample(count: 4_000, using: &b))
            #expect(abs(Double(samples.filter { $0 == 0 }.count) / 4_000 - p0) < 0.03)
        }
        #expect(try hurdle.quantile(0.35) == 0)
        #expect(try hurdle.quantile(0.36) == 1)
        #expect(try inflated.quantile(0.36) == 0)
    }

    @Test("極稀有正值用條件反函數抽樣，結構零的機率可為零或一")
    func rarePositive() throws {
        let d = try ZeroModifiedCount.hurdle(CountDistribution.poisson(rate: 1e-40), probability: 0)
        #expect(try d.quantile(0) == 1)
        #expect(try d.probability(of: 0) == 0)
        #expect(abs(try d.tails(at: 1).logUpper - log(5e-41)) < 2e-13)
        #expect(abs(try #require(d.moments().variance) / 5e-41 - 1) < 1e-12)
        var a = SimulationRNG(seed: 5)
        #expect(try d.sample(count: 10, using: &a) == [Int](repeating: 1, count: 10))
        let degenerate = try ZeroModifiedCount.hurdle(CountDistribution.poisson(rate: 0), probability: 1)
        #expect(try degenerate.quantile(1) == 0)
        #expect(try degenerate.moments().variance == 0)
        let simple = try ZeroModifiedCount.zeroInflated(poisson, probability: 0)
        #expect(try simple.logProbability(of: 1) == poisson.logProbability(of: 1))
        #expect(throws: ProbabilityError.self) {
            try ZeroModifiedCount.hurdle(CountDistribution.poisson(rate: 0), probability: 0.99)
        }
        #expect(throws: ProbabilityError.self) { try ZeroModifiedCount.hurdle(poisson, probability: -.infinity) }
        #expect(throws: ProbabilityError.self) { try ZeroModifiedCount.zeroInflated(poisson, probability: .nan) }
        #expect(throws: ProbabilityError.self) {
            try ZeroModifiedCount.zeroInflated(AffineInteger(poisson, location: -1), probability: 0.3)
        }
    }

    @Test("負尺度的連續變換反轉雙尾，分位數保留缺口的最左解")
    func affineContinuous() throws {
        let e = ContinuousDistribution.exponential(rate: 2)
        let d = try AffineContinuous(e, location: 3, scale: -4)
        #expect(try d.tails(at: 4).upper == 0)
        #expect(try d.logDensity(at: 5) == -.infinity)
        #expect(abs(try d.logDensity(at: 0) + log(2.0) + 1.5) < 1e-14)
        #expect(try d.tails(at: -1_997).logLower == -1_000)
        #expect(try d.quantile(0) == -.infinity)
        #expect(try d.quantile(1) == 3)
        #expect(abs(try d.quantile(1e-200) - (3 + 2 * log(1e-200))) < 1e-11)
        #expect(try d.moments() == DistributionMoments(mean: 1, variance: 4))
        let separated = try ContinuousMixture(
            components: [ContinuousDistribution.uniform(), ContinuousDistribution.uniform(lower: 4, upper: 5)],
            weights: [1, 1])
        let reflected = try AffineContinuous(separated, scale: -1)
        #expect(abs(try reflected.quantile(0.5) + 4) < 1e-14)
        var a = SimulationRNG(seed: 18), b = a
        #expect(try d.sample(using: &a) == 3.0.addingProduct(-4, e.sample(using: &b)))
        #expect(throws: ProbabilityError.self) { try AffineContinuous(e, scale: 0) }
        #expect(throws: ProbabilityError.self) { try AffineContinuous(e, location: .nan) }
        #expect(throws: ProbabilityError.self) { try d.tails(at: .nan) }
    }

    @Test("整數仿射變換保留格點，負尺度時上尾不含該點")
    func affineInteger() throws {
        let b = CountDistribution.binomial(trials: 5, probability: 0.5)
        for step in [3, -3] {
            let d = try AffineInteger(b, location: -2, scale: step)
            let points = (0...5).map { -2 + step * $0 }
            let probs = try (0...5).map { try b.probability(of: $0) }
            for x in -20...20 {
                let p = points.indices.filter { points[$0] <= x }.map { probs[$0] }.reduce(0, +)
                #expect(abs(try d.cdf(x) - p) < 1e-13)
                #expect(abs(try d.probability(of: x) - (points.firstIndex(of: x).map { probs[$0] } ?? 0)) < 1e-13)
            }
            #expect(try d.quantile(0) == points.min())
            #expect(try d.quantile(1) == points.max())
            #expect(try d.quantile(0.5) == points.sorted()[2])
            #expect(try d.quantile(0.5, upperTail: true) == points.sorted()[2])
            let m = try d.moments()
            #expect(m.mean == -2 + 2.5 * Double(step) && m.variance == 11.25)
            var a = SimulationRNG(seed: 1), c = a
            #expect(try d.sample(using: &a) == -2 + step * b.sample(using: &c))
        }
        let two = CountDistribution.binomial(trials: 2, probability: 1)
        let wide = try AffineInteger(two, location: Int.min, scale: Int.max)
        #expect(try wide.quantile(0.5) == Int.max - 1)
        #expect(try wide.probability(of: Int.max - 1) == 1)
        #expect(try wide.cdf(Int.max) == 1)
        #expect(try wide.cdf(Int.min) == 0)
        let overflow = try AffineInteger(two, scale: Int.min)
        #expect(throws: ProbabilityError.self) { try overflow.quantile(0.5) }
        #expect(throws: ProbabilityError.self) { try AffineInteger(b, scale: 0) }
    }
}
