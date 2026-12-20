import Foundation
import StatSwiftDistributions
import Testing

@Suite("區間截斷與設限")
struct TruncationTests {
    private let normal = ContinuousDistribution.normal()
    private let poisson = CountDistribution.poisson(rate: 4)

    @Test("標準常態超過四十個標準差，對照 110 位精度的 erfc 與動差")
    func remoteContinuousTail() throws {
        for hi: Double in [41, .infinity] {
            let d = try TruncatedContinuous(normal, lower: 40, upper: hi)
            #expect(abs(d.logNormalization + 804.6084420137538) < 1e-12)
            #expect(try d.density(at: 39) == 0)
            #expect(try d.cdf(40) == 0)
            #expect(try d.cdf(hi) == 1)
            #expect(try d.quantile(0) == 40)
            #expect(try d.quantile(0, upperTail: true) == hi)
            let t = try d.tails(at: 40.01)
            #expect(abs(try d.logDensity(at: 40.01) - 3.2894534805491154) < 1e-12)
            #expect(abs(t.logLower + 1.1090239316144377) < 2e-12)
            #expect(abs(t.logUpper + 0.4002996573438223) < 1e-12)
            #expect(abs(try d.quantile(t.upper, upperTail: true) - 40.01) < 1e-13)
            let m = try d.moments()
            #expect(abs(try #require(m.mean) - 40.024968847207264) < 2e-11)
            #expect(abs(try #require(m.variance) - 0.0006226683785913888) < 2e-12)
        }
        let left = try TruncatedContinuous(normal, upper: -40)
        #expect(abs(try left.tails(at: -40.01).logLower + 0.4002996573438223) < 1e-12)
        let x = try left.quantile(1e-200)
        #expect(abs(try left.tails(at: x).logLower - log(1e-200)) < 1e-11)
        let right = try TruncatedContinuous(ContinuousDistribution.exponential(rate: 2), lower: 600)
        #expect(abs(try right.quantile(1e-250, upperTail: true) - (600 - log(1e-250) / 2)) < 1e-11)
    }

    @Test("極窄區間以對數密度補足兩個尾機率相減的精度，對照多倍精度結果")
    func narrowIntervals() throws {
        let tiny = try TruncatedContinuous(normal, lower: 0, upper: 0x1p-100)
        #expect(abs(tiny.logNormalization + 70.23365658919920) < 5e-13)
        #expect(abs(try tiny.cdf(0x1p-101) - 0.5) < 5e-13)
        let m = try tiny.moments()
        #expect(abs(try #require(m.mean) / 0x1p-101 - 1) < 1e-10)
        #expect(abs(try #require(m.variance) / (0x1p-200 / 12) - 1) < 1e-9)
        let narrow = try TruncatedContinuous(normal, lower: 40, upper: 40 + 0x1p-30)
        #expect(abs(narrow.logNormalization + 821.7133539686295) < 1e-11)
        #expect(abs(try narrow.tails(at: 40 + 0x1p-31).logLower + 0.69314717124672) < 1e-11)
        let u = try TruncatedContinuous(ContinuousDistribution.uniform(), lower: -10, upper: 0.75)
        #expect(try u.quantile(0) == 0)
        #expect(try u.quantile(1) == 0.75)
        #expect(try u.logDensity(at: 1) == -.infinity)
    }

    @Test("截斷後的有限動差、發散動差與自訂計算上限分開處理")
    func truncatedMoments() throws {
        let d = try TruncatedContinuous(ContinuousDistribution.cauchy(), lower: -1, upper: 1)
        let m = try d.moments(relativeTolerance: 1e-11)
        #expect(abs(try #require(m.mean)) < 1e-12)
        #expect(abs(try #require(m.variance) - (4 / Double.pi - 1)) < 1e-12)
        #expect(throws: ProbabilityError.self) { try d.moments(relativeTolerance: .nan) }
        #expect(throws: ProbabilityError.self) { try d.moments(relativeTolerance: 1e-12, maxEvaluations: 1) }
        let half = try TruncatedContinuous(ContinuousDistribution.cauchy(), lower: 0)
        #expect(try half.moments().mean == nil)
        let p = try TruncatedContinuous(ContinuousDistribution.pareto(minimum: 1, shape: 1.5), lower: 2)
        let pm = try p.moments()
        #expect(abs(try #require(pm.mean) - 6) < 1e-7)
        #expect(pm.variance == nil)
        let distant = try TruncatedContinuous(normal, lower: -100_000, upper: 100_000)
        let dm = try distant.moments()
        #expect(abs(try #require(dm.mean)) < 1e-10)
        #expect(abs(try #require(dm.variance) - 1) < 1e-9)
    }

    @Test("卜瓦松截斷的封閉區間對照 R 與多倍精度級數")
    func truncatedCounts() throws {
        let d = try TruncatedInteger(poisson, lower: 3, upper: 8)
        #expect(try d.cdf(2) == 0)
        #expect(try d.cdf(8) == 1)
        #expect(try d.probability(of: 9) == 0)
        #expect(abs(try d.probability(of: 3) - 0.26381909547738697) < 1e-13)
        #expect(abs(try d.probability(of: 8) - 0.04020100502512563) < 1e-13)
        #expect(try d.quantile(0) == 3)
        #expect(try d.quantile(1) == 8)
        #expect(try d.quantile(0.7) == 5)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 4.630653266331658) < 1e-12)
        #expect(abs(try #require(m.variance) - 2.006799070730544) < 1e-12)
        let rare = try TruncatedInteger(CountDistribution.poisson(rate: 1), lower: 200)
        #expect(abs(rare.logNormalization + 864.2269997746446) < 1e-12)
        #expect(abs(try rare.probability(of: 200) - 0.9950249987563727) < 3e-13)
        #expect(abs(try rare.tails(at: 200).logUpper + 5.303329658396267) < 5e-13)
        let rm = try rare.moments()
        #expect(abs(try #require(rm.mean) - 200.00499975127453) < 1e-12)
        #expect(abs(try #require(rm.variance) - 0.005024498855418843) < 1e-13)
        #expect(throws: ProbabilityError.self) { try rare.quantile(1) }
        let bounded = try TruncatedInteger(CountDistribution.poisson(rate: 1), lower: 200, upper: 205)
        #expect(abs(try bounded.logProbability(of: 201) + 5.308292325819954) < 5e-13)
        #expect(try bounded.quantile(1e-18, upperTail: true) == 205)
        let single = try TruncatedInteger(poisson, lower: 4, upper: 4)
        #expect(try single.probability(of: 4) == 1)
        #expect(try single.moments().variance == 0)
        #expect(throws: ProbabilityError.self) { try d.moments(relativeTolerance: 1e-9, maxEvaluations: 1) }
    }

    @Test("截斷保留正機率支撐點，包含混合成分之間的空隙與極小權重")
    func disconnectedSupport() throws {
        let first = ContinuousDistribution.uniform(lower: 0, upper: 1)
        let middle = ContinuousDistribution.uniform(lower: 3, upper: 4)
        let last = ContinuousDistribution.uniform(lower: 6, upper: 7)
        let d = try ContinuousMixture(components: [first, middle, last], logWeights: [0, -1_000, 0])
        let t = try TruncatedContinuous(d, lower: 1.5, upper: 5)
        #expect(try t.quantile(0) == 3)
        #expect(try t.quantile(1) == 4)
        #expect(abs(try t.cdf(3.5) - 0.5) < 1e-13)
        #expect(abs(t.logNormalization + 1_000 + log(2.0)) < 1e-12)
        #expect(throws: ProbabilityError.self) { try TruncatedContinuous(d, lower: 1, upper: 3) }
        let atoms = try IntegerMixture(
            components: [0, 3, 6].map { CountDistribution.binomial(trials: $0, probability: 1) },
            logWeights: [0, -1_000, 0])
        let u = try TruncatedInteger(atoms, lower: 2, upper: 5)
        #expect(try u.quantile(0) == 3)
        #expect(try u.quantile(1) == 3)
        #expect(try u.probability(of: 3) == 1)
        #expect(abs(u.logNormalization + 1_000 + log(2.0)) < 1e-12)
        #expect(throws: ProbabilityError.self) { try TruncatedInteger(atoms, lower: 1, upper: 2) }
    }

    @Test("設限的常態觀測在端點使用質量，內部保留原密度，對照 R")
    func censoredContinuous() throws {
        let d = try CensoredContinuous(normal, lower: -1, upper: 2)
        #expect(abs(try d.logProbability(of: -1) + 1.8410216450092636) < 1e-14)
        #expect(abs(try d.logProbability(of: 2) + 3.7831843336820317) < 1e-14)
        #expect(try d.density(at: -1) == 0)
        #expect(try d.density(at: 2) == 0)
        #expect(try d.density(at: 0) == normal.density(at: 0))
        #expect(try d.probability(of: 0) == 0)
        #expect(try d.cdf(-1.1) == 0)
        #expect(try d.cdf(-1) == normal.cdf(-1))
        #expect(try d.tails(at: 2).upper == 0)
        #expect(try d.quantile(0.1) == -1)
        #expect(try d.quantile(1e-200, upperTail: true) == 2)
        #expect(abs(try d.logLikelihood([-1, 0, 2]) + 6.543144511895968) < 1e-13)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 0.07482476797085667) < 1e-12)
        #expect(abs(try #require(m.variance) - 0.7126989923971256) < 1e-12)
        let stopped = try CensoredContinuous(ContinuousDistribution.exponential(rate: 2), upper: 500)
        #expect(try stopped.logLikelihood([500]) == -1_000)
        #expect(try stopped.quantile(0) == 0)
        let collapsed = try CensoredContinuous(ContinuousDistribution.uniform(), lower: 4)
        #expect(try collapsed.probability(of: 4) == 1)
        #expect(try collapsed.moments().variance == 0)
    }

    @Test("整數設限的右端點質量含本身，左右端點相同時退化")
    func censoredInteger() throws {
        let d = try CensoredInteger(poisson, lower: 2, upper: 6)
        #expect(abs(try d.probability(of: 2) - 0.23810330555354436) < 1e-14)
        #expect(abs(try d.probability(of: 6) - 0.21486961296959475) < 1e-14)
        #expect(try d.probability(of: 7) == 0)
        #expect(try d.tails(at: 5) == poisson.tails(at: 5))
        #expect(try d.quantile(1) == 6)
        #expect(try d.quantile(0) == 2)
        let m = try d.moments()
        #expect(abs(try #require(m.mean) - 3.914459251869468) < 1e-13)
        #expect(abs(try #require(m.variance) - 2.156234721165522) < 1e-13)
        let single = try CensoredInteger(poisson, lower: -1, upper: -1)
        #expect(try single.quantile(0.3) == -1)
        #expect(try single.probability(of: -1) == 1)
        let left = try CensoredInteger(poisson, upper: Int.min)
        #expect(try left.probability(of: Int.min) == 1)
    }

    @Test("固定種子驗證截斷與設限的取值及端點頻率")
    func intervalSampling() throws {
        var a = SimulationRNG(seed: 823), b = a
        let c = try TruncatedContinuous(normal, lower: 40)
        let i = try TruncatedInteger(poisson, lower: 3, upper: 8)
        let u = try c.sample(count: 500, using: &a)
        let v = try i.sample(count: 500, using: &a)
        #expect(try u == c.sample(count: 500, using: &b))
        #expect(try v == i.sample(count: 500, using: &b))
        #expect(u.allSatisfy { $0 >= 40 } && abs(u.reduce(0, +) / 500 - 40.025) < 0.005)
        #expect(v.allSatisfy { (3...8).contains($0) })
        let e = try CensoredContinuous(normal, upper: 0)
        let f = try CensoredInteger(poisson, lower: 2, upper: 6)
        let x = try e.sample(count: 5_000, using: &a)
        let y = try f.sample(count: 5_000, using: &a)
        #expect(try x == e.sample(count: 5_000, using: &b))
        #expect(try y == f.sample(count: 5_000, using: &b))
        #expect(abs(Double(x.filter { $0 == 0 }.count) / 5_000 - 0.5) < 0.03)
        #expect(abs(Double(y.filter { $0 == 6 }.count) / 5_000 - 0.21487) < 0.03)
    }

    @Test("無效界限、空支撐集與無效觀測不得當作零機率的合法分配")
    func invalidIntervals() throws {
        #expect(throws: ProbabilityError.self) { try TruncatedContinuous(normal, lower: 1, upper: 1) }
        #expect(throws: ProbabilityError.self) { try TruncatedContinuous(normal, upper: .nan) }
        #expect(throws: ProbabilityError.self) { try TruncatedContinuous(ContinuousDistribution.uniform(), lower: 2) }
        #expect(throws: ProbabilityError.self) { try TruncatedInteger(poisson, lower: 2, upper: 1) }
        #expect(throws: ProbabilityError.self) { try TruncatedInteger(poisson, upper: -1) }
        #expect(throws: ProbabilityError.self) { try CensoredContinuous(normal, lower: 1, upper: 0) }
        #expect(throws: ProbabilityError.self) { try CensoredContinuous(normal, upper: -.infinity) }
        #expect(throws: ProbabilityError.self) { try CensoredInteger(poisson, lower: 1, upper: 0) }
        let d = try CensoredContinuous(normal, lower: -1)
        #expect(throws: ProbabilityError.self) { try d.probability(of: .nan) }
        #expect(throws: ProbabilityError.self) { try d.tails(at: .nan) }
        #expect(throws: ProbabilityError.self) { try d.quantile(-0.1) }
    }
}
