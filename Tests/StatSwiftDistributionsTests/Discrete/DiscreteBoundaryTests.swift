import Foundation
import StatSwiftDistributions
import Testing

@Suite("整數分配邊界與固定種子抽樣")
struct DiscreteBoundaryTests {
    @Test("恰在機率跳點時取最小支撐點")
    func quantileAtJump() throws {
        let d = FiniteDiscreteDistribution.uniform(lower: 1, upper: 10)
        for i in 1...9 {
            let p = Double(i) / 10
            #expect(try d.quantile(p) == i)
            #expect(try d.quantile(p, upperTail: true) == 10 - i)
        }
        #expect(try FiniteDiscreteDistribution.bernoulli(probability: 0.1).quantile(0.9) == 0)
        #expect(try DiscreteMassTable.diceSum(dice: 1, sides: 6).quantile(0.5) == 3)
        #expect(try DiscreteMassTable.wilcoxonSignedRank(size: 6).quantile(0.5) == 10)
        #expect(try DiscreteMassTable.wilcoxonSignedRank(size: 6).quantile(0.5, upperTail: true) == 10)
        #expect(try DiscreteDistribution.geometric(probability: 0.1).quantile(0.1) == 0)
    }

    @Test("十億次貝他－二項及下溢時的對數機率")
    func large() throws {
        let n = 1_000_000_000, k = 100_000_000
        let uniform = FiniteDiscreteDistribution.betaBinomial(trials: n, alpha: 1, beta: 1)
        #expect(abs(try uniform.cdf(k) - Double(k + 1) / Double(n + 1)) < 1e-14)
        let triangular = FiniteDiscreteDistribution.betaBinomial(trials: n, alpha: 2, beta: 1)
        let expected = Double(k + 1) * Double(k + 2) / (Double(n + 1) * Double(n + 2))
        #expect(abs(try triangular.cdf(k) - expected) < 1e-14)
        let rare = DiscreteDistribution.discreteLomax(shape: 1e-200, scale: 1e200)
        #expect(abs(try rare.tails(at: 0).logLower + 400 * log(10.0)) < 1e-12)
        #expect(abs(try rare.logProbability(of: 0) + 400 * log(10.0)) < 1e-12)
    }

    @Test("固定種子模擬各類抽樣法，檢查平均、變異數及左尾頻率")
    func simulations() throws {
        typealias C = CompoundCountDistribution
        let loss = try DiscreteMassTable.categorical(values: [0, 1, 4], weights: [1, 2, 1])
        let laws: [any IntegerLaw] = [
            FiniteDiscreteDistribution.betaBinomial(trials: 10, alpha: 2, beta: 5),
            DiscreteDistribution.betaNegativeBinomial(successes: 3, alpha: 9, beta: 4),
            C.skellam(positiveRate: 1.2, negativeRate: 3.5),
            C.hermite(singleRate: 1.2, clusterRate: 2),
            C.delaporte(poissonRate: 1.2, successes: 2.5, probability: 0.4),
            C.polyaAeppli(rate: 2, probability: 0.6),
            C.neymanTypeA(rate: 2, clusterMean: 1.5),
            C.poissonLindley(rate: 1.2), C.poissonInverseGaussian(mean: 2.2, shape: 4),
            C.compoundPoisson(rate: 4, severity: loss),
            BranchingDistribution.borel(rate: 0.3), BranchingDistribution.generalizedPoisson(rate: 2, dispersion: 0.25),
            try DiscreteMassTable.markovBinomial(trials: 8, initialProbability: 0.2,
                                                 successAfterFailure: 0.35, successAfterSuccess: 0.65)
        ]
        var generator = SimulationRNG(seed: 5182)
        for d in laws {
            let stats = try d.moments(), q = try d.quantile(0.5)
            let mean = try #require(stats.mean), variance = try #require(stats.variance)
            let sample = try d.sample(count: 8_192, using: &generator)
            let x = sample.map { Double($0) }, n = Double(sample.count)
            let observed = x.reduce(0,+) / n
            let v = x.reduce(0) { $0 + ($1 - observed) * ($1 - observed) } / (n - 1)
            let proportion = Double(sample.filter { $0 <= q }.count) / n
            #expect(abs(observed - mean) < 5 * sqrt(variance / n), "\(d)")
            #expect(abs(v / variance - 1) < 0.2, "\(d)")
            #expect(abs(try d.cdf(q) - proportion) < 0.03, "\(d)")
        }
    }
}
