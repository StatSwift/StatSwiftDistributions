import Foundation
import StatSwiftDistributions
import Testing

@Suite("卡方加權和與常態乘積")
struct QuadraticFormTests {
    typealias Weighted = WeightedChiSquareDistribution
    typealias Product = ProductNormalDistribution

    @Test("級數與一維積分的密度及雙尾，參考值由 Validation/references/weighted_chi_square.py 產生")
    func reference() throws {
        typealias Row = ([Double], [Double], [Double], Double, Double, Double, Double)
        let rows: [Row] = [
            ([0.6, 0.3, 0.1], [1, 1, 1], [0, 0, 0], 2,
             -2.0445323102255673, -0.13234247014426557, -2.0878038149326378),
            ([0.6, 0.3, 0.1], [2, 2, 2], [0, 0, 0], 6,
             -4.3153109223022584, -0.016234034665109968, -4.1287513716670163),
            ([0.7, 0.3], [1, 1], [6, 2], 15,
             -4.7738010477891021, -0.02259651795273187, -3.801236441419889),
            ([0.7, 0.3], [1, 1], [6, 2], 0.01,
             -3.8869728915780655, -8.504984239432214, -0.00020247725423068779),
            ([5, 1, 0.2], [1, 2.5, 4], [0, 1.5, 0], 120,
             -15.541748611099178, -1.7096883275753562e-6, -13.279200323481775),
            ([1, -0.5], [3, 4], [0, 0], 2,
             -2.1368515594922995, -0.35050597245617282, -1.2185168147017933),
            ([1, 0.4, -0.7], [2, 1, 3], [1, 0, 0.5], -3,
             -2.9887625569478109, -2.3574828852291593, -0.099442714990702911)
        ]
        for (weights, df, shifts, x, density, lower, upper) in rows {
            let law = try Weighted(weights: weights, degreesOfFreedom: df, noncentralities: shifts)
            let t = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - density) < 1e-12)
            #expect(abs(t.logLower - lower) < 1e-12)
            #expect(abs(t.logUpper - upper) < 1e-12)
            let useUpper = t.upper < t.lower
            let q = try law.quantile(useUpper ? t.upper : t.lower, upperTail: useUpper)
            #expect(abs(q - x) < 1e-11 * max(1, abs(x)))
            // 全部變號後左右對調，尺度放大不影響機率。
            let mirror = try Weighted(weights: weights.map { -1e90 * $0 }, degreesOfFreedom: df, noncentralities: shifts)
            #expect(abs(try mirror.tails(at: -1e90 * x).logLower - upper) < 1e-12)
        }
    }

    @Test("單一項、相同權重與幾乎相同的權重都等於卡方")
    func chiSquare() throws {
        let base = ContinuousDistribution.chiSquare(degreesOfFreedom: 7, noncentrality: 3)
        let merged = try Weighted(weights: [2, 2, 0], degreesOfFreedom: [3, 4, 9], noncentralities: [1, 2, 5])
        let near = try Weighted(weights: [2, 2.0000000000001], degreesOfFreedom: [3, 4], noncentralities: [1, 2])
        for x in [1e-6, 0.5, 9, 70, 900] {
            let t = try base.tails(at: x)
            for law in [merged, near] {
                let u = try law.tails(at: 2 * x)
                #expect(abs(u.logLower - t.logLower) < 1e-10 * max(1, abs(t.logLower)))
                #expect(abs(u.logUpper - t.logUpper) < 1e-10 * max(1, abs(t.logUpper)))
                let d = try law.logDensity(at: 2 * x) + log(2.0) - base.logDensity(at: x)
                #expect(abs(d) < 1e-10 * max(1, x))
            }
        }
        let normal = try Weighted(weights: [0], normalStandardDeviation: 2)
        #expect(try normal.cdf(3) == ContinuousDistribution.normal(sd: 2).cdf(3))
    }

    @Test("兩個自由度為 2 的項是指數變數之差或和，遠尾保留相對精度")
    func exponentials() throws {
        // aE₁ − bE₂ 在 x > 0 的上尾為 a/(a+b) exp(−x/a)。wχ²₂ 是平均 2w 的指數變數。
        let law = try Weighted(weights: [1.5, -0.5], degreesOfFreedom: [2, 2])
        for x in [1e-9, 2, 60, 3_000] {
            #expect(abs(try law.tails(at: x).logUpper - (log(0.75) - x / 3)) < 1e-11 * max(1, x))
            #expect(abs(try law.tails(at: -x).logLower - (log(0.25) - x)) < 1e-11 * max(1, x))
            #expect(abs(try law.logDensity(at: x) - (-log(4.0) - x / 3)) < 1e-11 * max(1, x))
        }
        let sum = try Weighted(weights: [1.5, 0.5], degreesOfFreedom: [2, 2])
        // 靠近零的下尾為 x²/(2·3·1)。
        #expect(abs(try sum.tails(at: 1e-10).logLower - log(1e-20 / 6)) < 1e-9)
        #expect(abs(try sum.tails(at: 2_000).logUpper - (log(1.5) - 2_000.0 / 3)) < 1e-9)
        let mixed = try Weighted(weights: [1.5, -0.5], degreesOfFreedom: [2, 2], normalStandardDeviation: 1e-9)
        #expect(abs(try mixed.tails(at: 2).logUpper - law.tails(at: 2).logUpper) < 1e-12)
    }

    @Test("貝索函數密度與原點的端點值")
    func besselDensity() throws {
        // log(K₀(z)/π) 由 mpmath 以 25 位計算。
        let rows = [(1e-6, 1.4894184194575882), (0.4, -1.0362978710063914),
                    (3, -4.5046076704911198), (60, -62.968177080368075)]
        let product = try Product(means: (0, 0), standardDeviations: (2, 3))
        let difference = try Weighted(weights: [0.5, -0.5])
        for (z, expected) in rows {
            #expect(abs(try product.logDensity(at: -6 * z) + log(6.0) - expected) < 1e-12 * max(1, z))
            #expect(abs(try difference.logDensity(at: z) - expected) < 1e-12 * max(1, z))
        }
        #expect(try product.logDensity(at: 0) == .infinity)
        #expect(try difference.logDensity(at: 0) == .infinity)
        #expect(try Weighted(weights: [1, 2], degreesOfFreedom: [0.5, 1]).logDensity(at: 0) == .infinity)
        #expect(try Weighted(weights: [1, 2], degreesOfFreedom: [2, 1]).logDensity(at: 0) == -.infinity)
        let half = try Weighted(weights: [1, 4]).density(at: 0)
        #expect(abs(half - 0.25) < 1e-15)
    }

    @Test("常態乘積對照條件常態積分，參考值由 Validation/references/product_normal.py 產生")
    func productReference() throws {
        typealias Row = ((Double, Double), (Double, Double), Double, Double, Double, Double, Double)
        let rows: [Row] = [
            ((0, 0), (1, 1), 0, 0.7, -1.5594579733195228, -0.16851339015180737, -1.8638138420680255),
            ((0.5, 0.3), (1, 1), 0, -0.9898415, -2.0719973716908908, -2.3025850429876314, -0.10536052121409471),
            ((0.39, 0.42), (0.11, 0.15), 0.25, 0.31, 0.06614434464136152, -0.064259347447488495, -2.7767857072129634),
            ((1, -2), (0.5, 2), -0.8, -9, -4.0192559291003574, -2.9831537355140247, -0.051959725908478393),
            ((2, 3), (1, 1), 0.9, 40, -11.225881026939372, -3.9489066818244958e-5, -10.139506458250412)
        ]
        for (means, sd, rho, x, density, lower, upper) in rows {
            let law = try Product(means: means, standardDeviations: sd, correlation: rho)
            let t = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - density) < 1e-12)
            #expect(abs(t.logLower - lower) < 1e-12)
            #expect(abs(t.logUpper - upper) < 1e-12)
        }
        // RMediation 文件列出 p = 0.1 的下、上尾分位數。
        let law = try Product(means: (0.5, 0.3), standardDeviations: (1, 1))
        #expect(abs(try law.quantile(0.1) + 0.9898415) < 1e-6)
        #expect(abs(try law.quantile(0.1, upperTail: true) - 1.433774) < 1e-6)
        #expect(abs(try Product(means: (0, 0), standardDeviations: (1, 1)).quantile(0.5)) < 1e-14)
    }

    @Test("動差與固定種子抽樣")
    func momentsAndSamples() throws {
        let weighted = try Weighted(weights: [1, 0.4, -0.7], degreesOfFreedom: [2, 1, 3],
                                    noncentralities: [1, 0, 0.5], normalStandardDeviation: 0.5)
        let product = try Product(means: (1, -2), standardDeviations: (0.5, 2), correlation: -0.8)
        let cases: [(any ContinuousLaw, Double, Double)] = [
            (weighted, 0.95, 2 * (4 + 0.16 + 0.49 * 4) + 0.25), (product, -2.8, 9.84)
        ]
        for (law, mean, variance) in cases {
            let m = try law.moments()
            #expect(abs(try #require(m.mean) - mean) < 1e-13)
            #expect(abs(try #require(m.variance) - variance) < 1e-12)
            var first = SimulationRNG(seed: 1961), second = first
            let xs = try law.sample(count: 20_000, using: &first)
            #expect(try law.sample(count: 5, using: &second) == Array(xs.prefix(5)))
            #expect(abs(xs.reduce(0, +) / 20_000 - mean) < 5 * sqrt(variance / 20_000))
            for p in [0.1, 0.8] {
                let cut = try law.quantile(p)
                let share = Double(xs.filter { $0 <= cut }.count) / 20_000
                #expect(abs(share - p) < 5 * sqrt(p * (1 - p) / 20_000))
            }
        }
    }

    @Test("支撐集與無效參數")
    func boundaries() throws {
        let positive = try Weighted(weights: [1, 2]), negative = try Weighted(weights: [-1, -2])
        #expect(try positive.cdf(-1) == 0)
        #expect(try positive.quantile(0) == 0)
        #expect(try positive.logDensity(at: -0.1) == -.infinity)
        #expect(try negative.cdf(0) == 1)
        #expect(try negative.quantile(1) == 0)
        #expect(try negative.quantile(0) == -.infinity)
        #expect(throws: ProbabilityError.self) { try positive.cdf(.nan) }
        #expect(throws: ProbabilityError.self) { try positive.quantile(-0.1) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: []) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [0, 0]) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [1, .nan]) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [1], degreesOfFreedom: [1, 2]) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [1], degreesOfFreedom: [0]) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [1], noncentralities: [-1]) }
        #expect(throws: ProbabilityError.self) { try Weighted(weights: [1], normalStandardDeviation: -1) }
        for rho in [1, -1, 1.5, Double.nan] {
            #expect(throws: ProbabilityError.self) {
                try Product(means: (0, 0), standardDeviations: (1, 1), correlation: rho)
            }
        }
        #expect(throws: ProbabilityError.self) { try Product(means: (0, 0), standardDeviations: (0, 1)) }
        #expect(throws: ProbabilityError.self) { try Product(means: (.infinity, 0), standardDeviations: (1, 1)) }
    }
}
