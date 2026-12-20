import Foundation
import StatSwiftDistributions
import Testing

@Suite("複合與混合計數")
struct CompoundCountTests {
    typealias C = CompoundCountDistribution

    @Test("與 SciPy 的 Skellam、獨立卷積、混合質量及逆高斯積分對照")
    func reference() throws {
        let skew = C.skellam(positiveRate: 3.1, negativeRate: 4.2)
        let rows: [DiscreteReference] = [
            .init(skew, -4, -2.523583638306708, -1.7014559167017178, -0.201403764246646,
                  0, -1.1, 7.3),
            .init(skew, 3, -3.088652061982681, -0.04261149483877231, -3.176861322960758,
                  0, -1.1, 7.3),
            .init(C.hermite(singleRate: 2.2, clusterRate: 1.3, clusterSize: 3), 3,
                  -2.3768035057013517, -1.337290189137154, -0.3045653740938824, 8, 6.1, 13.9),
            .init(C.delaporte(poissonRate: 2.2, successes: 1.7, probability: 0.35), 3,
                  -1.9887334403986554, -1.1233580884851577, -0.3933181161875541,
                  7, 5.357142857142857, 11.220408163265319),
            .init(C.polyaAeppli(rate: 2.2, probability: 0.35), 3,
                  -2.4397826752678577, -0.9899212251116645, -0.464587861963527,
                  8, 6.285714285714288, 29.63265306122451),
            .init(C.neymanTypeA(rate: 2.2, clusterMean: 1.7), 3,
                  -2.0477897764951503, -0.6113409843380887, -0.7822466977715777,
                  5, 3.74, 10.098),
            .init(C.poissonLindley(rate: 1.3), 3, -2.632176575278155, -0.07349713800037927,
                  -2.647032315202418, 1, 1.1036789297658864, 2.098074965604411),
            .init(C.poissonInverseGaussian(mean: 2.2, shape: 3.4), 3,
                  -2.0932145471304224, -0.23217427631804036, -1.5741091072515276,
                  3, 2.2, 5.331764705882354)
        ]
        for row in rows {
            try row.check()
            try checkUpperQuantile(row.law, p: 1e-60)
            #expect(throws: ProbabilityError.self) { try row.law.quantile(1) }
        }
    }

    @Test("任意非負整數損失額的複合卜瓦松與獨立卜瓦松拆分")
    func compound() throws {
        let loss = try DiscreteMassTable.categorical(values: [0, 1, 3], weights: [5, 1, 2])
        let compound = C.compoundPoisson(rate: 8, severity: loss)
        let hermite = C.hermite(singleRate: 1, clusterRate: 2, clusterSize: 3)
        for i in 0...36 {
            let p = try compound.logProbability(of: i), q = try hermite.logProbability(of: i)
            let c = try compound.tails(at: i), d = try hermite.tails(at: i)
            #expect(abs(p - q) < 1e-12)
            #expect(abs(c.logLower - d.logLower) < 1e-12)
            #expect(abs(c.logUpper - d.logUpper) < 1e-12)
        }
        #expect(abs(try #require(compound.moments().mean) - 7) < 1e-13)
        #expect(abs(try #require(compound.moments().variance) - 19) < 1e-13)
        try checkIntegerDraws(compound)
        try checkUpperQuantile(compound, p: 1e-80)
        let jump = try DiscreteMassTable.categorical(values: [2, 4], weights: [1, 1])
        let even = C.compoundPoisson(rate: 2, severity: jump)
        #expect(try even.probability(of: 5) == 0)
        #expect(try even.quantile(0.97) % 2 == 0)
    }

    @Test("支撐集有空隙、單側與退化的特例")
    func degenerate() throws {
        let even = C.hermite(singleRate: 0, clusterRate: 1.2)
        #expect(try even.probability(of: 3) == 0)
        #expect(try even.quantile(0.99) % 2 == 0)
        let negative = C.skellam(positiveRate: 0, negativeRate: 1.2)
        #expect(try negative.quantile(1) == 0)
        #expect(try negative.probability(of: 1) == 0)
        #expect(abs(try negative.cdf(-1) + exp(-1.2) - 1) < 1e-14)
        #expect(throws: ProbabilityError.self) { try negative.quantile(0) }
        let poisson = CountDistribution.poisson(rate: 3)
        for i in 0...10 {
            let d = C.polyaAeppli(rate: 3, probability: 1)
            #expect(abs(try d.probability(of: i) - poisson.probability(of: i)) < 1e-14)
        }
        let zero = try DiscreteMassTable.categorical(values: [0], weights: [1])
        for d: C in [.compoundPoisson(rate: 2, severity: zero), .neymanTypeA(rate: 0, clusterMean: 1),
                     .skellam(positiveRate: 0, negativeRate: 0), .hermite(singleRate: 0, clusterRate: 0),
                     .delaporte(poissonRate: 0, successes: 2, probability: 1)] {
            #expect(try d.quantile(0) == 0)
            #expect(try d.quantile(1) == 0)
            #expect(try d.probability(of: 0) == 1)
            #expect(try d.moments().variance == 0)
            try checkIntegerDraws(d)
        }
    }

    @Test("小參數、不可表示的計數與無效輸入")
    func invalid() throws {
        let tiny = C.poissonLindley(rate: 1e-200)
        #expect(abs(try tiny.tails(at: 0).logLower - (log(2.0) - 400 * log(10.0))) < 1e-11)
        let loss = try DiscreteMassTable.categorical(values: [-1, 0, 2], weights: [1, 2, 3])
        for d: C in [.skellam(positiveRate: .nan, negativeRate: 2), .compoundPoisson(rate: 1, severity: loss),
                     .poissonInverseGaussian(mean: 1, shape: -1), .polyaAeppli(rate: 0.4, probability: 0),
                     .poissonLindley(rate: .infinity), .neymanTypeA(rate: 1, clusterMean: -0.5),
                     .delaporte(poissonRate: 1, successes: 0, probability: 0.5),
                     .hermite(singleRate: 1, clusterRate: 1, clusterSize: .max)] {
            #expect(throws: ProbabilityError.self) { try d.tails(at: .min) }
            #expect(throws: ProbabilityError.self) { try d.moments() }
        }
        let skew = C.skellam(positiveRate: 1.5, negativeRate: 2)
        #expect(throws: ProbabilityError.self) { try skew.logProbability(of: .min) }
        #expect(throws: ProbabilityError.self) { try skew.tails(at: .max) }
        #expect(throws: ProbabilityError.self) { try skew.quantile(.nan) }
    }
}
