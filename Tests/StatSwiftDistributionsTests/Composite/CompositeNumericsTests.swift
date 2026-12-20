import Foundation
import StatSwiftDistributions
import Testing

@Suite("組合分配的數值邊界")
struct CompositeNumericsTests {
    @Test("分位機率為最接近一的浮點數時，以補機率的對數比較")
    func nearOne() throws {
        let base = ContinuousDistribution.exponential(rate: 1)
        let d = try ContinuousMixture(components: [base, base], weights: [2, 3])
        let p = 1.0.nextDown
        let q = try d.quantile(p), upper = try d.quantile(1 - p, upperTail: true)
        #expect(abs(q + log1p(-p)) < 1e-12)
        #expect(abs(q - upper) < 1e-12)
        let left = try AffineContinuous(base, scale: -1)
        #expect(abs(try left.quantile(p, upperTail: true) - log1p(-p)) < 1e-12)
    }

    @Test("遠離原點的混合仍保留組間變異數，極小權重與巨大原子的乘積可表示")
    func centeredVariance() throws {
        let offset = 1e16
        let close = try MixedDistribution(
            components: [.atom(offset), .atom(offset + 2)], weights: [1, 1])
        #expect(try close.moments().variance == 1)
        let distant = try MixedDistribution(
            components: [.atom(0), .atom(1e200)], logWeights: [0, -900])
        let m = try distant.moments()
        #expect(abs(try #require(m.mean) / exp(-900 + log(1e200)) - 1) < 1e-12)
        #expect(abs(try #require(m.variance) / exp(-900 + 2 * log(1e200)) - 1) < 1e-12)
        let same = try MixedDistribution(components: [.atom(1e300), .atom(1e300)], weights: [1, 2])
        #expect(try same.moments().variance == 0)
    }

    @Test("分離支撐集的混合在權重累積值恰好相等時取較小支撐點")
    func boundariesOfJumps() throws {
        for (i, k) in [(1, 10), (2, 10), (3, 10), (4, 10), (6, 10), (7, 10), (9, 10)] {
            let p = Double(i) / Double(k)
            let m = try MixedDistribution(components: [.atom(-3), .atom(8)], weights: [Double(i), Double(k - i)])
            #expect(try m.quantile(p) == -3, "\(p)")
            #expect(try m.quantile(p + 1e-12) == 8, "\(p)")
            #expect(try m.quantile(Double(k - i) / Double(k), upperTail: true) == -3, "\(p)")
        }
    }

    @Test("極窄截斷的標準常態仍可計算二次動差")
    func narrowVariance() throws {
        let x = try TruncatedContinuous(ContinuousDistribution.normal(), lower: 40, upper: 40 + 0x1p-30)
        let m = try x.moments()
        #expect(abs(try #require(m.variance) / 7.228014483236696e-20 - 1) < 1e-8)
    }

    @Test("端點密度無限的貝他和伽瑪截斷動差，以 R 的形狀遞移公式對照")
    func singularLimits() throws {
        let rows: [(ContinuousDistribution, Double, Double, Double, Double)] = [
            (.beta(alpha: 0.15, beta: 0.25), 0, 0.9, 0.19933179287009206, 0.07883184151822259),
            (.beta(alpha: 0.15, beta: 0.25), 0.1, 1, 0.69429149580887495, 0.09739280457073302),
            (.beta(alpha: 0.05, beta: 1.1), 0, 0.99, 0.04320194729795587, 0.01908589949923508),
            (.gamma(shape: 0.02, rate: 2), 0, 0.1, 0.0017820225046035936, 0.00008385812360127755),
            (.gamma(shape: 4, rate: 3), 2, .infinity, 2.5136612021857925, 0.231598435307113)
        ]
        for (law, a, b, mean, variance) in rows {
            let d = try TruncatedContinuous(law, lower: a, upper: b)
            let m = try d.moments()
            #expect(abs(try #require(m.mean) - mean) < 2e-10, "\(law)")
            #expect(abs(try #require(m.variance) - variance) < 2e-10, "\(law)")
        }
    }

    @Test("整數變換與設限在表示範圍兩端的結果或超出範圍錯誤")
    func integerBounds() throws {
        let b = CountDistribution.binomial(trials: 2, probability: 0.5)
        let d = try AffineInteger(b, scale: Int.min)
        #expect(throws: ProbabilityError.self) { try d.quantile(0.1) }
        #expect(try d.quantile(0.5) == Int.min)
        #expect(try d.quantile(0.9) == 0)
        let c = try CensoredInteger(CountDistribution.poisson(rate: 0.1), upper: Int.max)
        #expect(try c.quantile(0.5) == 0)
    }

    @Test("極大的正值卜瓦松以原動差扣除零，有限尾和可提早達到誤差界")
    func wideCountSupport() throws {
        let high = try ZeroModifiedCount.hurdle(CountDistribution.poisson(rate: 1e8), probability: 0.2)
        let m = try high.moments(relativeTolerance: 1e-10, maxEvaluations: 64)
        #expect(abs(try #require(m.mean) - 8e7) < 1e-7)
        #expect(abs(try #require(m.variance) / (1.6e15 + 8e7) - 1) < 1e-13)
        let wide = try CensoredInteger(CountDistribution.poisson(rate: 1), upper: 1_000_000)
        let v = try wide.moments(relativeTolerance: 1e-10, maxEvaluations: 128)
        #expect(abs(try #require(v.variance) - 1) < 1e-12)
    }

    @Test("截斷仿射柯西分配時保留側仍無有限平均數")
    func transformedCauchy() throws {
        let d = try AffineContinuous(ContinuousDistribution.cauchy(), location: 1, scale: -2)
        let r = try TruncatedContinuous(d, lower: 1)
        #expect(try r.moments().mean == nil)
    }

    @Test("極值與次序統計量改變厚尾次方，依新尾端判定動差是否存在")
    func heavyTails() throws {
        let p = ContinuousDistribution.pareto(minimum: 1, shape: 1.5)
        let low = try ContinuousExtremum(minimumOf: [p, p])
        let high = try ContinuousExtremum(maximumOf: [p, p])
        let l = try low.moments(), h = try high.moments()
        #expect(abs(try #require(l.mean) - 1.5) < 1e-8)
        #expect(abs(try #require(l.variance) - 0.75) < 1e-8)
        #expect(abs(try #require(h.mean) - 4.5) < 1e-8)
        #expect(h.variance == nil)
        let d = try ContinuousOrderStatistic(ContinuousDistribution.cauchy(), rank: 2, sampleSize: 3)
        let m = try d.moments()
        #expect(abs(try #require(m.mean)) < 1e-8)
        #expect(m.variance == nil)
    }
}
