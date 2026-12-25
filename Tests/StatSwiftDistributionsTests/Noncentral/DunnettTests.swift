import Foundation
import StatSwiftDistributions
import Testing

@Suite("多對一比較的最大 t 統計量")
struct DunnettTests {
    typealias Law = TestStatisticDistribution

    @Test("固定節點高斯積分的密度與雙尾，參考值由 Validation/references/dunnett.py 產生")
    func reference() throws {
        let equal = 0.5.squareRoot()
        let unequal = [8.0, 10, 15].map { sqrt($0 / ($0 + 12)) }
        typealias Row = (Law, Double, Double, Double, Double)
        let rows: [Row] = [
            (.dunnett(comparisons: 3, degreesOfFreedom: 20), 2.54,
             -2.2746244612755557, -0.05133112718240539, -2.9950137222688826),
            (.dunnett(comparisons: 4, degreesOfFreedom: 30, twoSided: false), 2.25,
             -2.2698919464399823, -0.05179251792296772, -2.9862940738794497),
            (.dunnettTwoSided(loadings: unequal, degreesOfFreedom: 41), 2.4,
             -2.0675512401279157, -0.057080688975343664, -2.891694005730039),
            (.dunnettOneSided(loadings: unequal, degreesOfFreedom: 41), -0.5,
             -1.5983126539926473, -2.297433877729726, -0.10593451431734958),
            (try .dunnett(controlSize: 20, treatmentSizes: [5, 40], degreesOfFreedom: 7.5, twoSided: false), 4.5,
             -5.884322677736863, -0.0022221983657590033, -6.110369211656142),
            (.dunnettOneSided(loadings: [0.9, -0.6, 0.2, 0], degreesOfFreedom: 12), 1.7,
             -1.1425286313160639, -0.2300193487488164, -1.5823979566251656),
            (.dunnett(comparisons: 9, degreesOfFreedom: .infinity), 2.7,
             -2.025191275111764, -0.04935040213766388, -3.0333830899866423),
            (.dunnettTwoSided(loadings: [equal, equal], degreesOfFreedom: 15), 0.05,
             -2.612844066635733, -6.300464806665492, -0.0018371379536523233)
        ]
        for (law, x, density, lower, upper) in rows {
            let d = try law.logDensity(at: x), t = try law.tails(at: x)
            #expect(abs(d - density) < 1e-12, "\(law)")
            #expect(abs(t.logLower - lower) < 1e-12, "\(law)")
            #expect(abs(t.logUpper - upper) < 1e-12, "\(law)")
            let q = try law.quantile(t.upper, upperTail: true)
            #expect(abs(q - x) < 1e-10 * max(1, x), "\(law)")
        }
    }

    /// 對照組 20 人、處理組 3、3、15 人，自由度 37。數值來自 multcomp 隨附的 recovery 範例輸出。
    @Test("重現 R multcomp 的不等組樣本數範例")
    func recovery() throws {
        let two = try Law.dunnett(controlSize: 20, treatmentSizes: [3, 3, 15], degreesOfFreedom: 37)
        let one = try Law.dunnett(controlSize: 20, treatmentSizes: [3, 3, 15], degreesOfFreedom: 37, twoSided: false)
        // multcomp 以隨機化積分求值，差距容許到最後一位顯示的數個單位。
        #expect(abs(try two.quantile(0.05, upperTail: true) - 2.4884) < 1e-3)
        #expect(abs(try one.quantile(0.1, upperTail: true) - 1.8428) < 1e-3)
        #expect(abs(try two.tails(at: 1.330).upper - 0.456) < 1e-3)
        #expect(abs(try two.tails(at: 1.884).upper - 0.182) < 1e-3)
        #expect(abs(try one.tails(at: 1.330).upper - 0.2411) < 1e-3)
        #expect(abs(try one.tails(at: 1.884).upper - 0.0924) < 1e-3)
    }

    @Test("單一比較等於 Student t 或常態")
    func singleComparison() throws {
        for df in [0.7, 6, Double.infinity] {
            let base: ContinuousDistribution = df.isInfinite ? .normal() : .studentT(degreesOfFreedom: df)
            let one = Law.dunnettOneSided(loadings: [0.6], degreesOfFreedom: df)
            let two = Law.dunnettTwoSided(loadings: [-0.6], degreesOfFreedom: df)
            for x in [1e-12, 0.4, 2.3, 30] {
                let t = try base.tails(at: x)
                #expect(try one.tails(at: x) == t)
                #expect(abs(try two.tails(at: x).logUpper - t.logUpper - log(2.0)) < 1e-12)
                #expect(abs(try two.logDensity(at: x) - base.logDensity(at: x) - log(2.0)) < 1e-12)
            }
            let near = try two.tails(at: 1e-12).logLower - base.logDensity(at: 0) - log(2e-12)
            #expect(abs(near) < 1e-12)
        }
    }

    @Test("λ 為 0 且分母固定時是獨立常態，等相關的單尾象限機率為 1/(k+1)")
    func independentAndOrthant() throws {
        let normal = ContinuousDistribution.normal()
        for k in [2, 5, 30] {
            let modulus = Law.studentizedMaximumModulus(comparisons: k, degreesOfFreedom: .infinity)
            for x in [0.01, 1.2, 3.5] {
                let each = try normal.tails(at: x).upper
                let logLower = Double(k) * log1p(-2 * each)
                #expect(abs(try modulus.tails(at: x).logLower - logLower) < 1e-11 * max(1, abs(logLower)))
            }
            // 分母不改變所有統計量同時為負的事件。
            for df in [3, Double.infinity] {
                let law = Law.dunnett(comparisons: k, degreesOfFreedom: df, twoSided: false)
                #expect(abs(try law.cdf(0) * Double(k + 1) - 1) < 1e-12)
            }
        }
    }

    @Test("極遠上尾趨近各項機率之和，極小值的雙尾下尾保留相對精度")
    func extremes() throws {
        let law = Law.dunnett(comparisons: 5, degreesOfFreedom: .infinity)
        let far = try ContinuousDistribution.normal().tails(at: 30).logUpper + log(10.0)
        #expect(abs(try law.tails(at: 30).logUpper - far) < 1e-10)
        // 靠近零時，三個統計量的聯合密度在原點的值乘以 (2x)³。相關矩陣的行列式為 1/2。
        let small = try Law.dunnett(comparisons: 3, degreesOfFreedom: .infinity).tails(at: 1e-9).logLower
        let expected = 3 * log(2e-9) - 1.5 * log(2 * Double.pi) - 0.5 * log(0.5)
        #expect(abs(small - expected) < 1e-11)
        // t 的尾端為冪次衰減，x 放大 10 倍時機率縮小 10^ν 倍。
        let heavy = Law.dunnett(comparisons: 3, degreesOfFreedom: 2.5)
        let ratio = try heavy.tails(at: 1e21).logUpper - heavy.tails(at: 1e20).logUpper
        #expect(abs(ratio + 2.5 * log(10.0)) < 1e-10)
        // 自由度極大時接近常態分母的結果。
        let nearly = try Law.dunnett(comparisons: 5, degreesOfFreedom: 1e9).tails(at: 2.5).upper
        #expect(abs(try law.tails(at: 2.5).upper - nearly) < 1e-8)
    }

    @Test("動差與固定種子抽樣")
    func momentsAndSamples() throws {
        // 兩個相關常態的最大值，平均為 √((1−ρ)/π)，平方的平均為 1。
        for loadings in [[0.5, 0.8], [0.9, -0.7]] {
            let rho = loadings[0] * loadings[1]
            let m = try Law.dunnettOneSided(loadings: loadings, degreesOfFreedom: .infinity).moments()
            let mean = sqrt((1 - rho) / .pi)
            #expect(abs(try #require(m.mean) - mean) < 1e-12)
            #expect(abs(try #require(m.variance) - (1 - mean * mean)) < 1e-12)
        }
        for law in [Law.dunnett(comparisons: 4, degreesOfFreedom: 9),
                    .dunnettOneSided(loadings: [0.2, 0.9, -0.4], degreesOfFreedom: 12)] {
            let m = try law.moments()
            let mean = try #require(m.mean), variance = try #require(m.variance)
            var first = SimulationRNG(seed: 1096), second = first
            let xs = try law.sample(count: 20_000, using: &first)
            #expect(try law.sample(count: 5, using: &second) == Array(xs.prefix(5)))
            #expect(abs(xs.reduce(0, +) / 20_000 - mean) < 5 * sqrt(variance / 20_000))
            let cut = try law.quantile(0.2, upperTail: true)
            let share = Double(xs.filter { $0 > cut }.count) / 20_000
            #expect(abs(share - 0.2) < 5 * sqrt(0.16 / 20_000))
        }
        let one = try Law.dunnett(comparisons: 3, degreesOfFreedom: 1).moments()
        let two = try Law.dunnett(comparisons: 3, degreesOfFreedom: 2).moments()
        #expect(one.mean == nil && one.variance == nil)
        #expect(two.mean != nil && two.variance == nil)
    }

    @Test("支撐集與無效參數")
    func boundaries() throws {
        let two = Law.dunnett(comparisons: 3, degreesOfFreedom: 10)
        let one = Law.dunnett(comparisons: 3, degreesOfFreedom: 10, twoSided: false)
        #expect(try two.cdf(-1) == 0)
        #expect(try two.quantile(0) == 0)
        #expect(try one.quantile(0) == -.infinity)
        #expect(try one.quantile(0, upperTail: true) == .infinity)
        #expect(try two.logDensity(at: 0) == -.infinity)
        #expect(throws: ProbabilityError.self) { try one.cdf(.nan) }
        #expect(throws: ProbabilityError.self) { try one.quantile(1.1) }
        #expect(throws: ProbabilityError.self) {
            try Law.dunnett(controlSize: 0, treatmentSizes: [3], degreesOfFreedom: 4)
        }
        for (loadings, df) in [([], 5.0), ([1, 0.2], 5), ([-1], 5), ([.nan], 5), ([0.5], 0), ([0.5], .nan)] {
            #expect(throws: ProbabilityError.self) {
                try Law.dunnettTwoSided(loadings: loadings, degreesOfFreedom: df).cdf(1)
            }
            #expect(throws: ProbabilityError.self) {
                try Law.dunnettOneSided(loadings: loadings, degreesOfFreedom: df).moments()
            }
        }
    }
}
