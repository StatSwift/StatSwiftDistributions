import Foundation
import StatSwiftDistributions
import Testing

@Suite("次序統計量與獨立變數極值")
struct OrderStatisticTests {
    private let normal = ContinuousDistribution.normal()
    private let poisson = CountDistribution.poisson(rate: 4)

    @Test("七次獨立常態樣本的第三個次序統計量對照 R 貝他分配與積分")
    func continuousOrder() throws {
        let d = try ContinuousOrderStatistic(normal, rank: 3, sampleSize: 7)
        let t = try d.tails(at: 0.45)
        #expect(abs(try d.logDensity(at: 0.45) + 1.6354082953818119) < 1e-13)
        #expect(abs(t.logLower + 0.04225227848014845) < 1e-13)
        #expect(abs(t.logUpper + 3.1851487528289764) < 1e-13)
        #expect(abs(try d.quantile(0.8) - 0.042017860832765) < 1e-12)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) + 0.3527069591529824) < 1e-10)
        #expect(abs(try #require(m.variance) - 0.2197215626238596) < 1e-10)
        let u = try d.quantile(1e-200, upperTail: true)
        #expect(abs(try d.tails(at: u).logUpper - log(1e-200)) < 1e-10)
        let first = try ContinuousOrderStatistic(ContinuousDistribution.uniform(), rank: 1, sampleSize: 6)
        #expect(abs(try first.density(at: 0) - 6) < 1e-13)
        #expect(try first.density(at: 1) == 0)
        #expect(try first.density(at: -1) == 0)
        #expect(try first.quantile(0) == 0)
        let last = try ContinuousOrderStatistic(normal, rank: 2, sampleSize: 2)
        #expect(abs(try last.tails(at: 40).logUpper + 804.6084420137538 - log(2.0)) < 1e-12)
        var a = SimulationRNG(seed: 29), b = a
        let sample = try d.sample(count: 2_000, using: &a)
        #expect(try sample == d.sample(count: 2_000, using: &b))
        #expect(abs(sample.reduce(0, +) / 2_000 + 0.3527) < 0.04)
    }

    @Test("已知端點次方的零乘無窮以單側極限決定")
    func singularEndpoints() throws {
        let a = ContinuousDistribution.beta(alpha: 0.5, beta: 1)
        let b = ContinuousDistribution.beta(alpha: 1, beta: 0.5)
        let maximum = try ContinuousOrderStatistic(a, rank: 2, sampleSize: 2)
        let minimum = try ContinuousOrderStatistic(b, rank: 1, sampleSize: 2)
        #expect(abs(try maximum.density(at: 0) - 1) < 1e-13)
        #expect(abs(try minimum.density(at: 1) - 1) < 1e-13)
        let tiny = try ContinuousOrderStatistic(
            ContinuousDistribution.gamma(shape: 0.2, rate: 3), rank: 2, sampleSize: 3)
        #expect(try tiny.density(at: 0) == .infinity)
        let zero = try ContinuousOrderStatistic(
            ContinuousDistribution.weibull(shape: 0.75, scale: 3), rank: 2, sampleSize: 3)
        #expect(try zero.density(at: 0) == 0)
        let independent = try ContinuousExtremum(maximumOf: [a, a])
        #expect(abs(try independent.density(at: 0) - 1) < 1e-13)
        let reflected = try AffineContinuous(a, location: 5, scale: -4)
        let same = try ContinuousExtremum(minimumOf: [reflected, reflected])
        #expect(abs(try same.density(at: 5) - 0.25) < 1e-13)
    }

    @Test("七次卜瓦松樣本的第三個次序統計量，含同值樣本，對照 R")
    func integerOrder() throws {
        let d = try IntegerOrderStatistic(poisson, rank: 3, sampleSize: 7)
        #expect(abs(try d.probability(of: 3) - 0.4313707125805235) < 1e-13)
        #expect(abs(try d.cdf(3) - 0.6506699094049891) < 1e-13)
        #expect(try d.probability(of: -1) == 0)
        #expect(try d.quantile(0.6) == 3)
        #expect(try d.quantile(0.3, upperTail: true) == 4)
        #expect(try d.quantile(0) == 0)
        #expect(throws: ProbabilityError.self) { try d.quantile(1) }
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 3.187319823259792) < 1e-11)
        #expect(abs(try #require(m.variance) - 0.842809448425765) < 1e-11)
        let first = try IntegerOrderStatistic(poisson, rank: 1, sampleSize: 2)
        #expect(abs(try first.tails(at: 200).logUpper - 2 * poisson.tails(at: 200).logUpper) < 1e-11)
        var a = SimulationRNG(seed: 210), b = a
        let sample = try d.sample(count: 2_000, using: &a)
        #expect(try sample == d.sample(count: 2_000, using: &b))
        #expect(abs(Double(sample.reduce(0, +)) / 2_000 - 3.1873) < 0.07)
    }

    @Test("獨立指數的最小值等於速率和的指數，最大值以聯集公式對照")
    func continuousExtrema() throws {
        let a = ContinuousDistribution.exponential(rate: 2)
        let b = ContinuousDistribution.exponential(rate: 5)
        let lo = try ContinuousExtremum(minimumOf: [a, b])
        let hi = try ContinuousExtremum(maximumOf: [a, b])
        #expect(abs(try lo.logDensity(at: 500) - log(7.0) + 3_500) < 1e-12)
        #expect(try lo.tails(at: 500).logUpper == -3_500)
        #expect(abs(try lo.quantile(1e-250, upperTail: true) + log(1e-250) / 7) < 1e-11)
        #expect(abs(try hi.tails(at: 500).logUpper + 1_000) < 1e-12)
        #expect(abs(try hi.cdf(1) - (1 - exp(-2.0)) * (1 - exp(-5.0))) < 1e-13)
        #expect(try hi.quantile(0) == 0)
        let lm = try lo.moments(), hm = try hi.moments()
        #expect(abs(try #require(lm.mean) - 1.0 / 7) < 1e-11)
        #expect(abs(try #require(lm.variance) - 1.0 / 49) < 1e-11)
        #expect(abs(try #require(hm.mean) - (0.7 - 1.0 / 7)) < 1e-11)
        let equal = try ContinuousExtremum(minimumOf: [normal, normal])
        #expect(abs(try equal.tails(at: -40).logLower + 804.6084420137538 - log(2.0)) < 1e-12)
        var x = SimulationRNG(seed: 14), y = x
        #expect(try lo.sample(using: &x) == min(a.sample(using: &y), b.sample(using: &y)))
        #expect(try hi.sample(using: &x) == max(a.sample(using: &y), b.sample(using: &y)))
    }

    @Test("獨立二項分配的最小值、最大值與同值質量，對照 R 完整列舉")
    func integerExtrema() throws {
        let a = CountDistribution.binomial(trials: 5, probability: 0.25)
        let b = CountDistribution.binomial(trials: 6, probability: 0.8)
        let lo = try IntegerExtremum(minimumOf: [a, b])
        let hi = try IntegerExtremum(maximumOf: [a, b])
        let rows = [(lo, 0.26484, 0.89824, 1.2457265, 0.92373198719775),
                    (hi, 0.014191875, 0.015204375, 4.8042735, 0.94338963719775)]
        for (d, p, f, mean, variance) in rows {
            #expect(abs(try d.probability(of: 2) - p) < 1e-13)
            #expect(abs(try d.cdf(2) - f) < 1e-13)
            #expect(try d.quantile(0.75) == d.quantile(0.25, upperTail: true))
            let m = try d.moments()
            #expect(abs(try #require(m.mean) - mean) < 1e-12)
            #expect(abs(try #require(m.variance) - variance) < 1e-12)
            var x = SimulationRNG(seed: 14), y = x
            #expect(try d.sample(count: 50, using: &x) == d.sample(count: 50, using: &y))
        }
        #expect(try lo.quantile(1) == 5)
        #expect(try hi.quantile(1) == 6)
        let bounded = try IntegerExtremum(minimumOf: [poisson, a])
        #expect(try bounded.quantile(1) == 5)
        #expect(try bounded.probability(of: 6) == 0)
    }

    @Test("名次與樣本數須合理，獨立變數集合不可為空")
    func invalidOrder() throws {
        for (k, n) in [(0, 2), (1, 0), (3, 2), (1, Int.max)] {
            #expect(throws: ProbabilityError.self) { try ContinuousOrderStatistic(normal, rank: k, sampleSize: n) }
            #expect(throws: ProbabilityError.self) { try IntegerOrderStatistic(poisson, rank: k, sampleSize: n) }
        }
        #expect(throws: ProbabilityError.self) { try ContinuousExtremum(minimumOf: []) }
        #expect(throws: ProbabilityError.self) { try IntegerExtremum(maximumOf: []) }
        let d = try ContinuousOrderStatistic(normal, rank: 1, sampleSize: 1)
        #expect(throws: ProbabilityError.self) { try d.tails(at: .nan) }
        #expect(throws: ProbabilityError.self) { try d.quantile(-1) }
    }
}
