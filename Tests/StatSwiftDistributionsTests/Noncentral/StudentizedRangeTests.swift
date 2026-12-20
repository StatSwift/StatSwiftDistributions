import Foundation
import StatSwiftDistributions
import Testing

@Suite("學生化全距")
struct StudentizedRangeTests {
    typealias Law = TestStatisticDistribution

    @Test("SciPy 的 studentized_range，含非整數與無窮自由度")
    func reference() throws {
        typealias Row = (Int, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (120, 800, 5.25, -0.4720287463188379, -0.5161020263472433, -0.9084279643771505),
            (20, 1.1, 4.8, -2.3229011444569805, -0.7840967689922067, -0.6097842114111285),
            (3, 7, 2, -1.1373696661090238, -0.4857143448334419, -0.9551810872398444),
            (4, 16, 3.5, -2.037817299279837, -0.1082390872180406, -2.2770441651924096),
            (6, 20.5, 4.25, -2.377367671950409, -0.06744303229100916, -2.730004003389592),
            (8, .infinity, 3.1, -0.8364625915679085, -0.4407318503119292, -1.0316041000898135),
            (3, .infinity, 0.5, -1.3579961019652045, -2.709380262270841, -0.0688979347772046),
            (12, 53, 6.5, -5.670744491080338, -0.0014848439595433298, -6.513187920111834),
            (5, 1.5, 0.9, -1.8246940738958344, -3.029608106396778, -0.04954175178821372)
        ]
        for (groups, df, x, d, lower, upper) in rows {
            let law = Law.studentizedRange(groups: groups, degreesOfFreedom: df)
            let density = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            #expect(abs(density - d) < 3e-10, "\(law)")
            #expect(abs(t.logLower - lower) < 3e-10, "\(law)")
            #expect(abs(t.logUpper - upper) < 3e-10, "\(law)")
        }
        let four = Law.studentizedRange(groups: 4, degreesOfFreedom: 16)
        let eight = Law.studentizedRange(groups: 8, degreesOfFreedom: .infinity)
        let a = try four.quantile(0.05, upperTail: true)
        let b = try eight.quantile(0.95)
        #expect(abs(a - 4.046093060626183) < 1e-10)
        #expect(abs(b - 4.286309409349045) < 1e-10)
    }

    @Test("三組時以殘差平面的極座標積分核對極端尾機率")
    func extremes() throws {
        let rows: [(Double, Double, Bool, Double, Double)] = [
            (3.8, 1_000_000, true, -3.925490352428281, -3.212510082892643),
            (1e18, 5, true, -201.6897461784605, -241.5268399399192),
            (1e-28, 8, false, -130.23333612974185, -65.06780634534862),
            (40, .infinity, true, -402.4707310454361, -399.4737526542566)
        ]
        for (x, df, upper, logP, d) in rows {
            let law = Law.studentizedRange(groups: 3, degreesOfFreedom: df)
            let t = try law.tails(at: x)
            let value = try law.logDensity(at: x)
            #expect(abs((upper ? t.logUpper : t.logLower) - logP) < 2e-10)
            #expect(abs(value - d) < 2e-10)
        }
    }

    @Test("極遠的常態全距上尾保留主指數，大組數可用次序統計量抽樣")
    func manyGroups() throws {
        let law = Law.studentizedRange(groups: 120, degreesOfFreedom: .infinity)
        let far = try law.tails(at: 1e20)
        #expect(abs(far.logUpper / 2.5e39 + 1) < 1e-13)
        var rng = SimulationRNG(seed: 370)
        let sample = try law.sample(count: 1_000, using: &rng)
        let below = sample.filter { $0 <= 5.25 }.count
        let reference = try law.cdf(5.25)
        #expect(abs(Double(below) / 1_000 - reference) < 0.06)
    }

    @Test("兩組的全距等於 √2 倍的絕對 t 統計量")
    func twoGroups() throws {
        for df in [0.5, 8, Double.infinity] {
            let law = Law.studentizedRange(groups: 2, degreesOfFreedom: df)
            let base = df.isInfinite ? ContinuousDistribution.normal() : .studentT(degreesOfFreedom: df)
            for x in [0.0, 1e-25, 1.5, 20] {
                let logUpper = try base.tails(at: x / sqrt(2)).logUpper + log(2.0)
                let logPDF = try base.logDensity(at: x / sqrt(2)) + log(2.0) / 2
                let t = try law.tails(at: x)
                let d = try law.logDensity(at: x)
                #expect(abs(t.logUpper - logUpper) < 2e-12)
                #expect(abs(d - logPDF) < 2e-12)
            }
        }
        let t = try Law.studentizedRange(groups: 2, degreesOfFreedom: .infinity).tails(at: 1e-100)
        #expect(abs(t.logLower - log(1e-100 / sqrt(Double.pi))) < 2e-12)
    }

    @Test("全距的一、二階動差及固定種子抽樣")
    func momentsAndSamples() throws {
        let rows: [(Int, Double, Double, Double)] = [
            (2, 8, 1.25, 1.1041666666666665),
            (3, .infinity, 1.692568750643269, 0.7891977106112598),
            (4, 16, 2.1619768498290317, 1.054447081313425),
            (8, .infinity, 2.847200612090555, 0.6721236716544805)
        ]
        for (groups, df, mean, variance) in rows {
            let law = Law.studentizedRange(groups: groups, degreesOfFreedom: df)
            let observed = try law.moments()
            let m = try #require(observed.mean)
            let v = try #require(observed.variance)
            #expect(abs(m - mean) < 2e-10)
            #expect(abs(v - variance) < 2e-10)
            var first = SimulationRNG(seed: 612), second = first
            let xs = try law.sample(count: 3_000, using: &first)
            let ys = try law.sample(count: 20, using: &second)
            #expect(xs.prefix(20).elementsEqual(ys))
            #expect(xs.allSatisfy { $0 > 0 && $0.isFinite })
            #expect(abs(xs.reduce(0, +) / 3_000 - mean) < 6 * sqrt(variance / 3_000))
        }
        let one = try Law.studentizedRange(groups: 5, degreesOfFreedom: 1).moments()
        let two = try Law.studentizedRange(groups: 5, degreesOfFreedom: 2).moments()
        #expect(one.mean == nil && one.variance == nil)
        #expect(two.mean != nil && two.variance == nil)
    }

    @Test("支撐集、端點與無效參數")
    func boundaries() throws {
        let law = Law.studentizedRange(groups: 4, degreesOfFreedom: 15)
        #expect(try law.quantile(0) == 0)
        #expect(try law.quantile(0, upperTail: true) == .infinity)
        #expect(try law.cdf(-1) == 0)
        #expect(try law.cdf(.infinity) == 1)
        #expect(try law.logDensity(at: 0) == -.infinity)
        #expect(try law.logDensity(at: .infinity) == -.infinity)
        #expect(throws: ProbabilityError.self) { try law.quantile(-0.1) }
        #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
        #expect(throws: ProbabilityError.self) { try law.cdf(.nan) }
        for (k, df) in [(1, 12.0), (0, 2), (2, 0), (4, .nan), (3, -.infinity)] {
            let invalid = Law.studentizedRange(groups: k, degreesOfFreedom: df)
            #expect(throws: ProbabilityError.self) { try invalid.cdf(-1) }
            #expect(throws: ProbabilityError.self) { try invalid.quantile(0) }
            #expect(throws: ProbabilityError.self) { try invalid.moments() }
            #expect(throws: ProbabilityError.self) {
                var rng = SimulationRNG(seed: 2)
                _ = try invalid.sample(using: &rng)
            }
        }
    }
}
