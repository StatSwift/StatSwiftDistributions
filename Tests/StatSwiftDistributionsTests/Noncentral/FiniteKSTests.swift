import Foundation
import StatSwiftDistributions
import Testing

@Suite("有限樣本、單一樣本的 Kolmogorov–Smirnov 分配")
struct FiniteKSTests {
    typealias Law = TestStatisticDistribution

    @Test("單側的密度、對數尾和分位數與 SciPy ksone 對照")
    func oneSided() throws {
        let rows: [(Int, Double, Double, Double, Double, Double)] = [
            (2, 0.35, 0.5306282510621703, -0.7497175320483397, -0.6396064136319154, 0.776393202250021),
            (4, 0.27, 0.7437946664580771, -0.6337642328312317, -0.7562803323584509, 0.5652158052926668),
            (10, 0.274, 0.7903739054781962, -0.20653851824479208, -1.6787608221733075, 0.36866333261296375),
            (25, 0.197, 0.9509606640271332, -0.13456380638851773, -2.07224433674895, 0.23767741734952758),
            (100, 0.333, -17.98883141332312, -1.0937194630398835e-10, -22.936266691201606, 0.12066568772965511)
        ]
        for (size, x, d, l, u, q) in rows {
            let law = Law.kolmogorovSmirnovOneSided(sampleSize: size)
            let value = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            let quantile = try law.quantile(0.05, upperTail: true)
            #expect(abs(value - d) < 2e-12)
            #expect(abs(t.logLower - l) < 2e-12)
            #expect(abs(t.logUpper - u) < 2e-12)
            #expect(abs(quantile - q) < 2e-12)
        }
    }

    @Test("雙側的密度與尾機率對照 mpmath 對 Durbin 矩陣公式的高精度微分")
    func twoSided() throws {
        let rows: [(Int, Double, Double, Double, Double)] = [
            (2, 0.35, 0.47000362924573555, -2.5257286443082554, -0.08338160893905106),
            (4, 0.27, 0.9706516363310912, -1.946658188767269, -0.1540260609258495),
            (8, 0.291, 1.4394596402944651, -0.5572025754076615, -0.8505245628218765),
            (10, 0.274, 1.4627561766379465, -0.4644516851190193, -0.9901515454185172),
            (12, 0.147, 1.2655966142437913, -2.5857952161242134, -0.07832500995494006),
            (25, 0.197, 1.6372462021335663, -0.2895481700466327, -1.3807168717201792),
            (25, 0.38, -3.2558232616982524, -0.0009379313952518819, -6.972302680066005),
            (45, 0.15, 1.8870024777595865, -0.27229334782343507, -1.4339345701657664),
            (50, 0.29, -3.9333555053188466, -0.0003222677331493459, -8.040289018030378)
        ]
        for (size, x, d, l, u) in rows {
            let law = Law.kolmogorovSmirnovTwoSided(sampleSize: size)
            let value = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            #expect(abs(value - d) < 2e-12, "\(size), \(x)")
            #expect(abs(t.logLower - l) < 2e-12, "\(size), \(x)")
            #expect(abs(t.logUpper - u) < 2e-12, "\(size), \(x)")
        }
        let law = Law.kolmogorovSmirnovTwoSided(sampleSize: 10)
        let q30 = try law.quantile(0.3)
        let q95 = try law.quantile(0.05, upperTail: true)
        #expect(abs(q30 - 0.20930551385946872) < 2e-12)
        #expect(abs(q95 - 0.409246084777504) < 2e-12)
    }

    @Test("極端尾端、分段公式與分位數反算")
    func extremes() throws {
        let one = Law.kolmogorovSmirnovOneSided(sampleSize: 100)
        let two = Law.kolmogorovSmirnovTwoSided(sampleSize: 100)
        let x = 1.0.nextDown
        let tiny = try one.tails(at: 1e-250)
        #expect(abs(tiny.logLower - log(1e-250)) < 1e-12)
        let lower = try two.tails(at: 0.00501)
        let expected = DistributionFunctions.logGammaPositive(101) + 100 * log(0.00002)
        #expect(abs(lower.logLower - expected) < 1e-10)
        let upper = try two.tails(at: x)
        #expect(abs(upper.logUpper - 100 * log1p(-x) - log(2.0)) < 1e-12)
        let a = try one.tails(at: 0.73)
        let b = try two.tails(at: 0.73)
        #expect(abs(a.logUpper + log(2.0) - b.logUpper) < 1e-12)
        let q = try two.quantile(1e-40, upperTail: true)
        let check = try two.tails(at: q)
        #expect(abs(check.logUpper - log(1e-40)) < 1e-10)
        let knot = Law.kolmogorovSmirnovTwoSided(sampleSize: 2)
        #expect(try knot.density(at: 0.5) == 2)
        let large = Law.kolmogorovSmirnovOneSided(sampleSize: 1_000)
        let moments = try large.moments()
        let mean = try #require(moments.mean)
        let variance = try #require(moments.variance)
        #expect(abs(mean - 0.019651606463099266) < 1e-12)
        #expect(abs(variance - 0.00010726382793178332) < 1e-12)
    }

    @Test("逐段積分 SciPy 的上尾取得動差，均勻次序統計量直接抽樣")
    func momentsAndSamples() throws {
        let rows: [(Law, Double, Double)] = [
            (.kolmogorovSmirnovOneSided(sampleSize: 1), 0.5, 1.0 / 12),
            (.kolmogorovSmirnovTwoSided(sampleSize: 1), 0.75, 1.0 / 48),
            (.kolmogorovSmirnovOneSided(sampleSize: 4), 0.27734375, 0.024968465169270843),
            (.kolmogorovSmirnovTwoSided(sampleSize: 4), 0.39697265625, 0.014572540918986077),
            (.kolmogorovSmirnovOneSided(sampleSize: 10), 0.183010784, 0.010406693473038693),
            (.kolmogorovSmirnovTwoSided(sampleSize: 10), 0.259193114905, 0.006375655442845407)
        ]
        for (law, m, v) in rows {
            let moments = try law.moments()
            let mean = try #require(moments.mean)
            let variance = try #require(moments.variance)
            #expect(abs(mean - m) < 2e-12)
            #expect(abs(variance - v) < 2e-12)
            var first = SimulationRNG(seed: 41), second = first
            let xs = try law.sample(count: 2_000, using: &first)
            let ys = try law.sample(count: 8, using: &second)
            #expect(xs.prefix(8).elementsEqual(ys))
            #expect(abs(xs.reduce(0, +) / 2_000 - mean) < 6 * sqrt(variance / 2_000))
        }
    }

    @Test("樣本數為一的均勻特例、支撐集與無效參數")
    func boundaries() throws {
        let one = Law.kolmogorovSmirnovOneSided(sampleSize: 1)
        let two = Law.kolmogorovSmirnovTwoSided(sampleSize: 1)
        #expect(try one.density(at: 0) == 1)
        #expect(try two.density(at: 1) == 2)
        #expect(try two.cdf(0.75) == 0.5)
        for (law, lo) in [(one, 0.0), (two, 0.5), (.kolmogorovSmirnovTwoSided(sampleSize: 10), 0.05)] {
            #expect(try law.quantile(0) == lo)
            #expect(try law.quantile(0, upperTail: true) == 1)
            #expect(try law.cdf(lo) == 0)
            #expect(try law.cdf(1.1) == 1)
            #expect(try law.logDensity(at: lo.nextDown) == -.infinity)
            #expect(try law.logDensity(at: 1.1) == -.infinity)
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.cdf(.nan) }
            #expect(throws: ProbabilityError.self) { try law.quantile(1.1) }
        }
        for law in [Law.kolmogorovSmirnovOneSided(sampleSize: -1), .kolmogorovSmirnovTwoSided(sampleSize: 0)] {
            #expect(throws: ProbabilityError.self) { try law.cdf(-1) }
            #expect(throws: ProbabilityError.self) { try law.quantile(0) }
            #expect(throws: ProbabilityError.self) { try law.moments() }
        }
    }
}
