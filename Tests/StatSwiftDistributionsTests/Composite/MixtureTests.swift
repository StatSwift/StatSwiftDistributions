import Foundation
import StatSwiftDistributions
import Testing

@Suite("有限混合與原子質量")
struct MixtureTests {
    private let normal = ContinuousDistribution.normal(mean: -1, sd: 2)
    private let exponential = ContinuousDistribution.exponential(rate: 0.7)
    private let poisson = CountDistribution.poisson(rate: 4)
    private let binomial = CountDistribution.binomial(trials: 6, probability: 0.4)

    @Test("異質混合的密度、雙尾、分位數、動差與成分後驗機率對照 R")
    func continuousReference() throws {
        let other = try AffineContinuous(ContinuousDistribution.exponential(rate: 1.4), scale: 2)
        let d = try ContinuousMixture(components: [normal, other], weights: [2, 3])
        let t = try d.tails(at: 1.2)
        #expect(abs(try d.logDensity(at: 1.2) + 1.49214897550562009) < 1e-13)
        #expect(abs(t.logLower + 0.37584718883154339) < 1e-13)
        #expect(abs(t.logUpper + 1.16061725896255941) < 1e-13)
        #expect(abs(try d.quantile(0.83) - 2.03662690533407664) < 1e-12)
        #expect(abs(try d.quantile(1e-250, upperTail: true) - 821.6220680353507) < 1e-10)
        #expect(try d.quantile(1, upperTail: true) == -.infinity)
        #expect(try d.quantile(1) == .infinity)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 0.45714285714285718) < 1e-14)
        #expect(abs(try #require(m.variance) - 4.24) < 1e-13)
        let r = try d.componentProbabilities(at: 1.2)
        #expect(abs(r[0] - 0.19374208365598805) < 1e-14)
        #expect(abs(r.reduce(0, +) - 1) < 1e-14)
        #expect(try d.componentProbabilities(at: -1) == [1, 0])
    }

    @Test("整數混合的質量、雙尾與動差對照 R，分位數容許負支撐點和缺口")
    func integerReference() throws {
        let d = try IntegerMixture(components: [binomial, poisson], weights: [3, 7])
        let t = try d.tails(at: 3)
        #expect(abs(try d.logProbability(of: 3) + 1.51548879313793305) < 1e-13)
        #expect(abs(t.logLower + 0.59843884681645809) < 1e-13)
        #expect(abs(t.logUpper + 0.79777259815011958) < 1e-13)
        #expect(try d.quantile(0.8) == 5)
        #expect(try d.quantile(0.2, upperTail: true) == 5)
        #expect(throws: ProbabilityError.self) { try d.quantile(1) }
        #expect(try d.componentProbabilities(at: 7) == [0, 1])
        #expect(throws: ProbabilityError.self) { try d.componentProbabilities(at: -1) }
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 3.52) < 1e-13)
        #expect(abs(try #require(m.variance) - 3.7696) < 1e-13)
        let a = try AffineInteger(CountDistribution.poisson(rate: 0), location: -12)
        let b = CountDistribution.binomial(trials: 3, probability: 1)
        let separated = try IntegerMixture(components: [a, b], logWeights: [1e6, 1e6])
        #expect(try separated.quantile(0) == -12)
        #expect(try separated.quantile(0.5) == -12)
        #expect(try separated.quantile(0.5.nextUp) == 3)
        #expect(try separated.quantile(1) == 3)
        #expect(try separated.probability(of: 2) == 0)
    }

    @Test("對數權重保留微小尾端，零權重不影響支撐集、動差或亂數")
    func extremeWeights() throws {
        let a = ContinuousDistribution.uniform(lower: -3, upper: -2)
        let b = ContinuousDistribution.uniform(lower: 3, upper: 4)
        let d = try ContinuousMixture(
            components: [a, b, ContinuousDistribution.cauchy()], logWeights: [-1_000, 0, -.infinity])
        #expect(try d.quantile(0) == -3)
        #expect(try d.quantile(1) == 4)
        #expect(try d.logDensity(at: -2.5) == -1_000)
        #expect(try d.tails(at: 0).logLower == -1_000)
        #expect(try d.componentProbabilities(at: -2.5) == [1, 0, 0])
        #expect(try d.moments().mean == 3.5)
        #expect(throws: ProbabilityError.self) { try d.componentProbabilities(at: 0) }
        let balanced = try ContinuousMixture(
            components: [a, b], weights: [.greatestFiniteMagnitude, .greatestFiniteMagnitude])
        #expect(abs(try balanced.quantile(0.5) + 2) < 1e-14)
        #expect(try balanced.quantile(0.51) > 3)
        let heavy = try ContinuousMixture(
            components: [a, ContinuousDistribution.cauchy()], logWeights: [0, -1_000])
        #expect(try heavy.moments().mean == nil)
        let edge = ContinuousDistribution.beta(alpha: 0.2, beta: 1)
        let divergent = try ContinuousMixture(components: [edge, edge], weights: [2, 2])
        #expect(try divergent.logDensity(at: 0) == .infinity)
        #expect(throws: ProbabilityError.self) { try divergent.componentProbabilities(at: 0) }
    }

    @Test("原子與連續成分的概似分開，重複原子合併，跳躍點採最左分位數")
    func atomsAndDensity() throws {
        let d = try MixedDistribution(
            components: [.atom(-2), .atom(0), .atom(0), .continuous(ContinuousDistribution.normal())],
            weights: [2, 1, 2, 5])
        #expect(abs(try d.cdf(-2) - 0.21137506597408962) < 1e-14)
        #expect(abs(try d.cdf(0) - 0.75) < 1e-14)
        #expect(abs(try d.cdf(2) - 0.98862493402591034) < 1e-14)
        #expect(abs(try d.density(at: 0) - 0.19947114020071635) < 1e-14)
        #expect(abs(try d.probability(of: 0) - 0.3) < 1e-14)
        #expect(try d.probability(of: 2) == 0)
        #expect(try d.quantile(0.15) == -2)
        #expect(try d.quantile(0.7) == 0)
        #expect(try d.quantile(0.26, upperTail: true) == 0)
        #expect(abs(try d.logLikelihood([-2, 0, 2]) + 6.425496430524655) < 1e-13)
        let r = try d.componentProbabilities(at: 0)
        #expect(r[0] == 0 && r[3] == 0 && abs(r[2] - 2 / 3.0) < 1e-14)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) + 0.4) < 1e-14)
        #expect(abs(try #require(m.variance) - 1.14) < 1e-14)
        let pure = try MixedDistribution.spikeAndSlab(
            spike: 5, probability: 1, slab: ContinuousDistribution.cauchy())
        #expect(try pure.quantile(0) == 5)
        #expect(try pure.quantile(1) == 5)
        #expect(try pure.moments().variance == 0)
        #expect(try pure.logDensity(at: 5) == -.infinity)
        let nested = try MixedDistribution(components: [.mixed(d), .mixed(pure)], weights: [1, 1])
        #expect(try nested.quantile(0.8) == 5)
        #expect(abs(try nested.probability(of: -2) - 0.1) < 1e-14)
    }

    @Test("固定種子可重現抽樣、原始索引及成分比率")
    func repeatableMixtures() throws {
        var a = SimulationRNG(seed: 1021), b = a
        let d = try ContinuousMixture(components: [normal, normal, exponential], weights: [2, 0, 3])
        let draws = try (0..<8_000).map { _ in try d.sampleWithComponent(using: &a) }
        #expect(try draws.map(\.value) == d.sample(count: draws.count, using: &b))
        #expect(!draws.contains { $0.component == 1 })
        #expect(abs(Double(draws.filter { $0.component == 2 }.count) / 8_000 - 0.6) < 0.025)
        let integer = try IntegerMixture(components: [binomial, poisson], weights: [3, 7])
        #expect(try integer.sample(count: 400, using: &a) == integer.sample(count: 400, using: &b))
        let spike = try MixedDistribution.spikeAndSlab(probability: 0.4, slab: normal)
        let sample = try spike.sample(count: 8_000, using: &a)
        #expect(try sample == spike.sample(count: 8_000, using: &b))
        #expect(abs(Double(sample.filter { $0 == 0 }.count) / 8_000 - 0.4) < 0.025)
    }

    @Test("空集合、權重錯誤、非有限原子、無效成分與觀測皆擲錯")
    func invalidMixtures() throws {
        for weights: [Double] in [[], [1, 1], [0], [-1], [.infinity], [.nan]] {
            #expect(throws: ProbabilityError.self) {
                try ContinuousMixture(components: [normal], weights: weights)
            }
        }
        for logs: [Double] in [[], [.infinity], [.nan], [-.infinity]] {
            #expect(throws: ProbabilityError.self) {
                try IntegerMixture(components: [poisson], logWeights: logs)
            }
        }
        #expect(throws: ProbabilityError.self) {
            try MixedDistribution(components: [.atom(.infinity)], weights: [1])
        }
        #expect(throws: ProbabilityError.self) {
            try MixedDistribution.spikeAndSlab(probability: 1.1, slab: normal)
        }
        #expect(throws: ProbabilityError.self) {
            try ContinuousMixture(components: [ContinuousDistribution.normal(sd: -1)], weights: [1])
        }
        let d = try ContinuousMixture(components: [normal], weights: [1])
        #expect(throws: ProbabilityError.self) { try d.tails(at: .nan) }
        #expect(throws: ProbabilityError.self) { try d.quantile(.nan) }
    }
}
