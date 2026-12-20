import Foundation
import StatSwiftDistributions
import Testing

@Suite("無界整數與重尾分配")
struct DiscreteDistributionTests {
    typealias D = DiscreteDistribution

    @Test("與 SciPy 的 geom、dlaplace、logser、yulesimon、zipf、betanbinom 對照")
    func scipy() throws {
        let rows: [DiscreteReference] = [
            .init(D.geometric(probability: 0.3), 3, -2.2739976361421332, -0.27456843330639796,
                  -1.4266997757549293, 3, 7.0 / 3, 70.0 / 9),
            .init(D.discreteLaplace(location: 1, decay: exp(-0.7)), 3, -2.489527051693843,
                  -0.08536606360436272, -2.5031860488854574, 2, 1, 3.918971261918556),
            .init(D.logarithmicSeries(probability: 0.9), 5, -2.9702729359711877,
                  -0.22964926753857243, -1.5838302069822388, 4, 3.908650337129267, 23.80895591335195),
            .init(D.yuleSimon(shape: 3.5), 4, -4.051008248735132, -0.02009171336657582,
                  -3.9174768561106097, 1, 1.4, 1.3066666666666666),
            .init(D.zeta(exponent: 4.1), 3, -4.577324470080024, -0.005938993793477704,
                  -5.129183582239167, 1, 1.1000589291080796, 0.2402285063811045),
            .init(D.betaNegativeBinomial(successes: 4, alpha: 3.5, beta: 2.1), 3, -2.249919557132973,
                  -0.36881450723825404, -1.1762074434983678, 4, 3.36, 26.7904)
        ]
        for row in rows { try row.check() }
    }

    @Test("連續分配向下取整的質量、尾機率、動差及上下尾分位數")
    func rounded() throws {
        // 各質量以 SciPy 的連續分配 CDF 或 SF 之差計算。Lomax 動差另用高精度 Hurwitz ζ。
        let rows: [DiscreteReference] = [
            .init(D.discreteWeibull(shape: 1.7, scale: 2.5), 2, -1.3917640759032843,
                  -0.2954478750662522, -1.3633523726386663, 2, 1.7333700061864739, 1.8911355004434673),
            .init(D.discreteLomax(shape: 3.2, scale: 2.5), 2, -2.6278070082674123,
                  -0.08361369201215617, -2.523063553165665, 1, 0.7376488015301407, 3.301503046492783),
            .init(D.discreteLogistic(location: -1.2, scale: 1.7), 2, -2.915574576352239,
                  -0.0811514323495853, -2.551739667643703, 0, -1.7000000000000544, 9.59105223971627),
            .init(D.discreteLogNormal(logMean: 0.7, logStandardDeviation: 0.6), 2, -1.3810106492849434,
                  -0.29200064114740326, -1.3734494402110486, 2, 1.9081060110605041, 2.617852207137488)
        ]
        for row in rows {
            try row.check()
            try checkUpperQuantile(row.law, p: 1e-18)
        }
        let law = D.discreteLaplace(location: -7, decay: 0.4, leftDecay: 0.6)
        let sum = try (-150...150).map { try law.probability(of: $0) }.reduce(0,+)
        #expect(abs(sum - 1) < 2e-15)
        let m = try #require(law.moments().mean)
        #expect(abs(m + 8.5 - 2.0 / 3) < 1e-14)
        #expect(try law.quantile(1e-60) < -200)
        #expect(throws: ProbabilityError.self) { try law.quantile(0) }
        try checkUpperQuantile(law)
    }

    @Test("對數級數與平移 ζ 的極端尾端，比對 40 位精度的 Lerch Φ 和 Hurwitz ζ")
    func extremes() throws {
        let nearOne = D.logarithmicSeries(probability: 1.0.nextDown)
        #expect(abs(try nearOne.tails(at: 1_000_000_000_000_000).logUpper + 3.0563377030798086) < 1e-13)
        let long = D.logarithmicSeries(probability: 0.75)
        #expect(abs(try long.tails(at: 4_000).logUpper + 1158.2513601716705) < 1e-12)
        let p = D.logarithmicSeries(probability: 0.9990234375)
        #expect(abs(try p.tails(at: 8_000).logUpper + 11.918664371278753) < 1e-13)
        let tiny = D.logarithmicSeries(probability: 1e-120)
        #expect(abs(try #require(tiny.moments().variance) / 5e-121 - 1) < 1e-14)
        let shifted = D.zeta(exponent: 3.4, offset: 3.25)
        #expect(abs(try shifted.tails(at: 1_000_000_000_000).logUpper + 63.1188867509089) < 1e-13)
        #expect(abs(try #require(shifted.moments().mean) - 3.2668460391708744) < 1e-13)
        #expect(abs(try #require(shifted.moments().variance) - 43.758066081700274) < 1e-12)
        let zeta = D.zeta(exponent: 1.25)
        #expect(abs(try zeta.tails(at: 1_000_000_000_000).logUpper + 7.046454009792382) < 1e-13)
        #expect(throws: ProbabilityError.self) { try zeta.quantile(1e-70, upperTail: true) }
        try checkUpperQuantile(shifted, p: 1e-20)
        try checkUpperQuantile(D.betaNegativeBinomial(successes: 2, alpha: 3, beta: 4), p: 1e-15)
        try checkUpperQuantile(long)
    }

    @Test("Sibuya、Gauss–Kuzmin 已知解析值、臨界形狀及不存在的動差")
    func powerLaws() throws {
        let s = D.sibuya(shape: 0.5)
        var survival = 1.0
        for k in 1...100 {
            let mass = survival * 0.5 / Double(k)
            survival -= mass
            #expect(abs(try s.probability(of: k) - mass) < 2e-14)
            #expect(abs(try s.tails(at: k).upper - survival) < 2e-14)
        }
        let g = D.gaussKuzmin
        #expect(abs(try g.probability(of: 1) - log2(4.0 / 3)) < 1e-15)
        #expect(abs(try g.tails(at: 2).upper - log2(4.0 / 3)) < 1e-15)
        try checkIntegerDraws(s)
        try checkIntegerDraws(g)
        for d: D in [s, g, .zeta(exponent: 2), .yuleSimon(shape: 1),
                     .betaNegativeBinomial(successes: 3, alpha: 1, beta: 2), .discreteLomax(shape: 1, scale: 1)] {
            let m = try d.moments()
            #expect(m.mean == nil && m.variance == nil)
        }
        for d: D in [.zeta(exponent: 3), .yuleSimon(shape: 2), .discreteLomax(shape: 2, scale: 2),
                     .betaNegativeBinomial(successes: 3, alpha: 2, beta: 1)] {
            let m = try d.moments()
            #expect(m.mean != nil && m.variance == nil)
        }
        for d: D in [.yuleSimon(shape: 1e-20), .sibuya(shape: 1e-20)] {
            #expect(abs(try d.tails(at: 2).lower / 1.5e-20 - 1) < 2e-14)
        }
        for d: D in [.sibuya(shape: 1), .geometric(probability: 1)] {
            #expect(try d.quantile(0) == d.quantile(1))
            #expect(try d.moments().variance == 0)
        }
    }

    @Test("無效參數、無窮分位數與整數界限")
    func invalid() throws {
        for d: D in [.geometric(probability: 0), .logarithmicSeries(probability: 1),
                     .betaNegativeBinomial(successes: .max, alpha: 1, beta: 2), .sibuya(shape: 1.01),
                     .discreteLaplace(location: .min, decay: 0.7), .discreteLaplace(decay: 1),
                     .discreteLogNormal(logMean: 1, logStandardDeviation: 0),
                     .discreteLogistic(location: .nan, scale: 3), .discreteLomax(shape: 0, scale: 1),
                     .discreteWeibull(shape: .infinity, scale: 1), .yuleSimon(shape: -0.1),
                     .zeta(exponent: 1), .zeta(exponent: 2, offset: -1)] {
            #expect(throws: ProbabilityError.self) { try d.cdf(.min) }
            #expect(throws: ProbabilityError.self) { try d.moments() }
        }
        let d = D.discreteWeibull(shape: 1, scale: 1)
        #expect(try d.probability(of: Int.min) == 0)
        #expect(throws: ProbabilityError.self) { try d.probability(of: .max) }
        #expect(throws: ProbabilityError.self) { try d.quantile(1) }
        #expect(throws: ProbabilityError.self) { try d.quantile(.nan) }
        #expect(throws: ProbabilityError.self) { try D.discreteLaplace(decay: 0.4).tails(at: .min) }
    }
}
