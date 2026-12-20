import Foundation
import StatSwiftDistributions
import Testing

@Suite("非中央 t、F 與貝他分配")
struct NoncentralDistributionTests {
    typealias Law = NoncentralDistribution

    @Test("SciPy 的 nct、ncf 與條件於分母卜瓦松變數的 ncf 加權和")
    func reference() throws {
        typealias Row = (Law, Double, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (.studentT(degreesOfFreedom: 11.5, noncentrality: 1.7), 2.2,
             -1.1555612663546153, -0.41678939359996947, -1.0763413237079935, 2.33452369404938, 4.395814144475342),
            (.studentT(degreesOfFreedom: 2.3, noncentrality: -0.6), 1.2,
             -2.604039604610253, -0.06910216418187111, -2.7065213562636172, -0.08365175225967712, 2.2154589121024966),
            (.studentT(degreesOfFreedom: 4, noncentrality: -1.5), -3.2,
             -2.151290052086911, -1.8708128780447693, -0.16723406238079297, -1.0077618721385437, 0.5208997077839399),
            (.studentT(degreesOfFreedom: 120, noncentrality: 18), 19,
             -1.5870037661656622, -0.3186920904262361, -1.298647636933033, 18.87100635189058, 21.351573634338692),
            (.studentT(degreesOfFreedom: 0.75, noncentrality: 1.4), 2,
             -1.9021528122964941, -0.7356978665689744, -0.6523334002470819, 4.640429829511968, 131.04296421517563),
            (.fisherF(numerator: 4.5, denominator: 15.2, noncentrality: 3.1), 2.5,
             -1.6781888356811387, -0.2941041934378151, -1.3672718127859853, 2.2767987067505246, 5.8806661187279605),
            (.fisherF(numerator: 9, denominator: 13, noncentrality: 250), 34,
             -3.647876914055223, -0.49337677879211356, -0.9430484971726184, 37.84150620637566, 76.35559868345618),
            (.beta(alpha: 2.5, beta: 4.7, noncentrality: 2.1), 0.3,
             0.6040630166453321, -1.3258162775014375, -0.30868248375933827, 0.5192046144665459, 0.7641712121115718),
            (.beta(alpha: 0.75, beta: 0.5, noncentrality: 5.2), 0.1,
             -2.4309947180307616, -4.700764948389708, -0.009129873088629316, 0.97438432364173, 0.999830258316662),
            (.doublyNoncentralF(numerator: 5.5, denominator: 8, numeratorNoncentrality: 3, denominatorNoncentrality: 5), 1.25,
             -0.9369089446108285, -0.417050843950578, -1.0758358920244906, 1.3619949220021121, 4.077268657694775),
            (.doublyNoncentralBeta(alpha: 1.7, beta: 4.4, numeratorNoncentrality: 3, denominatorNoncentrality: 1.5), 0.37,
             0.6666364602198678, -0.6723904422398002, -0.7143439099775895, 0.47314259979192663, 0.7426495071949982)
        ]
        for (law, x, d, l, u, q, r) in rows {
            let density = try law.logDensity(at: x)
            let t = try law.tails(at: x)
            let p70 = try law.quantile(0.7)
            let p975 = try law.quantile(0.025, upperTail: true)
            #expect(abs(density - d) < 2e-12, "\(law)")
            #expect(abs(t.logLower - l) < 2e-12, "\(law)")
            #expect(abs(t.logUpper - u) < 2e-12, "\(law)")
            #expect(abs(t.upper + t.lower - 1) < 3e-16)
            #expect(abs(p70 - q) < 1e-11 * max(1, abs(q)), "\(law)")
            #expect(abs(p975 - r) < 1e-11 * max(1, abs(r)), "\(law)")
        }
    }

    @Test("自由度二的 t 有常態閉式解，極小尾端以 mpmath 計算")
    func extremeT() throws {
        let cases: [(Double, Double, Double, Bool, Double)] = [
            (2, -42, -894.8301772215291, true, -894.8293324932937),
            (100, -8, -51.67437824355962, true, -47.76234697455818),
            (1.2, 38, -414.5215049370797, false, -420.2028560393638),
            (1e85, 1.5, -585.2944512118108, true, -390.26786548787685)
        ]
        for (x, delta, logPDF, upper, logP) in cases {
            let t = Law.studentT(degreesOfFreedom: 2, noncentrality: delta)
            let mirror = Law.studentT(degreesOfFreedom: 2, noncentrality: -delta)
            let tails = try t.tails(at: x)
            let reflected = try mirror.tails(at: -x)
            let d = try t.logDensity(at: x)
            #expect(abs((upper ? tails.logUpper : tails.logLower) - logP) < 3e-11)
            #expect(abs(d - logPDF) < 3e-11)
            #expect(tails.logLower == reflected.logUpper)
            #expect(tails.logUpper == reflected.logLower)
        }
        let t = Law.studentT(degreesOfFreedom: 7.5, noncentrality: 1.6)
        let atZero = try t.tails(at: 0)
        let normal = try ContinuousDistribution.normal().tails(at: -1.6)
        #expect(atZero == normal)
        let q = try t.quantile(1e-110, upperTail: true)
        let back = try t.tails(at: q)
        #expect(abs(back.logUpper - log(1e-110)) < 1e-10)
    }

    @Test("分別對常態分子及卜瓦松變數積分，核對近零自由度與極小檢定力")
    func powerTails() throws {
        let tiny = Law.studentT(degreesOfFreedom: 1e-20, noncentrality: 8.5)
        let p = try tiny.tails(at: 2)
        #expect(abs(p.logLower + 39.174820873300324) < 2e-12)
        let small = Law.studentT(degreesOfFreedom: 1e-8, noncentrality: 9)
        let q = try small.tails(at: 2)
        #expect(abs(q.logLower + 16.37034357081471) < 2e-12)
        let negative = Law.studentT(degreesOfFreedom: 8.5, noncentrality: -3.2)
        let upper = try negative.tails(at: 5)
        #expect(abs(upper.logUpper + 19.728261470375126) < 2e-12)
        let f = Law.fisherF(numerator: 2, denominator: 2_000, noncentrality: 1_500)
        let lower = try f.tails(at: 1)
        #expect(abs(lower.logLower + 702.0794093075476) < 1e-10)
        let beta = Law.doublyNoncentralBeta(alpha: 0.5, beta: 3.2, numeratorNoncentrality: 5, denominatorNoncentrality: 2)
        let x = try beta.quantile(1e-38, upperTail: true)
        let right = try beta.tails(at: x)
        let previous = try beta.tails(at: x.nextDown)
        #expect(right.logUpper <= log(1e-38) && previous.logUpper > log(1e-38))
    }

    @Test("非中央 t 的平方為非中央 F，貝他第二個形狀為一時有閉式解")
    func extremeRatio() throws {
        let t = Law.studentT(degreesOfFreedom: 8.5, noncentrality: 3.25)
        let f = Law.fisherF(numerator: 1, denominator: 8.5, noncentrality: 3.25 * 3.25)
        for x in [0.8, 3.5, 15, 1e60] {
            let left = try t.tails(at: -x).logLower
            let right = try t.tails(at: x).logUpper
            let fTail = try f.tails(at: x * x).logUpper
            #expect(abs(fTail - right - log1p(exp(left - right))) < 3e-11)
        }
        let beta = Law.beta(alpha: 1.25, beta: 1, noncentrality: 2_400)
        for x in [1e-250, 0.05, 0.99, 1.0.nextDown] {
            let lower = 1.25 * log(x) - 1_200 * (1 - x)
            let logPDF = lower + log(1.25 / x + 1_200)
            let value = try beta.tails(at: x)
            let d = try beta.logDensity(at: x)
            #expect(abs(value.logLower - lower) < 1e-10)
            #expect(abs(value.logUpper - log(-expm1(lower))) < 1e-10)
            #expect(abs(d - logPDF) < 1e-10)
        }
        let verySmall = try f.quantile(1e-105)
        let veryLarge = try f.quantile(1e-130, upperTail: true)
        let ps = try f.tails(at: verySmall)
        let pl = try f.tails(at: veryLarge)
        #expect(abs(ps.logLower - log(1e-105)) < 1e-10)
        #expect(abs(pl.logUpper - log(1e-130)) < 1e-10)
    }

    @Test("分子與分母同時有非中央參數時，交換後得到互補或倒數")
    func interchange() throws {
        let a = Law.doublyNoncentralBeta(alpha: 4, beta: 6, numeratorNoncentrality: 9, denominatorNoncentrality: 12)
        let b = Law.doublyNoncentralBeta(alpha: 6, beta: 4, numeratorNoncentrality: 12, denominatorNoncentrality: 9)
        let f = Law.doublyNoncentralF(numerator: 8, denominator: 12, numeratorNoncentrality: 9, denominatorNoncentrality: 12)
        let g = Law.doublyNoncentralF(numerator: 12, denominator: 8, numeratorNoncentrality: 12, denominatorNoncentrality: 9)
        for x in [0.01, 0.55, 0.995] {
            let y = 1.5 * x / (1 - x)
            let p = try a.tails(at: x)
            let q = try b.tails(at: 1 - x)
            let r = try f.tails(at: y)
            let s = try g.tails(at: 1 / y)
            #expect(abs(p.logUpper - q.logLower) < 1e-12)
            #expect(abs(p.logLower - r.logLower) < 1e-12)
            #expect(abs(r.logUpper - s.logLower) < 1e-12)
        }
    }

    @Test("與 SciPy 及高精度混合動差對照，固定種子能重現樣本")
    func momentsAndSamples() throws {
        let rows: [(Law, Double, Double)] = [
            (.studentT(degreesOfFreedom: 11.5, noncentrality: 1.7), 1.8219148296735819, 1.389573721836536),
            (.fisherF(numerator: 4.5, denominator: 15.2, noncentrality: 3.1), 1.9447811447811447, 2.326908656874987),
            (.beta(alpha: 2.5, beta: 4.7, noncentrality: 2.1), 0.4221670698552244, 0.030483904895608985),
            (.doublyNoncentralF(numerator: 5.5, denominator: 8, numeratorNoncentrality: 3, denominatorNoncentrality: 5),
             1.2208665610888714, 1.3126613992220635),
            (.doublyNoncentralBeta(alpha: 4, beta: 6, numeratorNoncentrality: 9, denominatorNoncentrality: 12),
             0.41427703400643725, 0.017228550713385226)
        ]
        for (law, mean, variance) in rows {
            let moments = try law.moments()
            let m = try #require(moments.mean)
            let v = try #require(moments.variance)
            #expect(abs(m - mean) < 2e-12)
            #expect(abs(v - variance) < 2e-12)
            var first = SimulationRNG(seed: 917), second = first
            let xs = try law.sample(count: 8_000, using: &first)
            let replica = try law.sample(count: 12, using: &second)
            #expect(xs.prefix(12).elementsEqual(replica))
            #expect(xs.allSatisfy { $0.isFinite })
            #expect(abs(xs.reduce(0, +) / 8_000 - mean) < 6 * sqrt(variance / 8_000))
        }
        let t1 = try Law.studentT(degreesOfFreedom: 1, noncentrality: 1).moments()
        let t2 = try Law.studentT(degreesOfFreedom: 2, noncentrality: 1).moments()
        let f2 = try Law.fisherF(numerator: 2, denominator: 2, noncentrality: 3).moments()
        let f4 = try Law.doublyNoncentralF(
            numerator: 2, denominator: 4, numeratorNoncentrality: 3, denominatorNoncentrality: 5
        ).moments()
        #expect(t1.mean == nil && t1.variance == nil)
        #expect(t2.mean != nil && t2.variance == nil)
        #expect(f2.mean == nil && f2.variance == nil)
        #expect(f4.mean != nil && f4.variance == nil)
    }

    @Test("非中央參數為零時等於原有的中央分配")
    func central() throws {
        let rows: [(Law, ContinuousDistribution)] = [
            (.studentT(degreesOfFreedom: 6, noncentrality: 0), .studentT(degreesOfFreedom: 6)),
            (.fisherF(numerator: 6, denominator: 9, noncentrality: 0), .fisherF(numerator: 6, denominator: 9)),
            (.beta(alpha: 3, beta: 4.5, noncentrality: 0), .beta(alpha: 3, beta: 4.5))
        ]
        for (law, central) in rows {
            let p = try law.tails(at: 0.38)
            let q = try central.tails(at: 0.38)
            let d = try law.logDensity(at: 0.38)
            let c = try central.logDensity(at: 0.38)
            #expect(abs(p.logLower - q.logLower) < 1e-13)
            #expect(abs(d - c) < 1e-13)
        }
    }

    @Test("支撐集、密度端點單側極限與例外")
    func boundaries() throws {
        let b = Law.doublyNoncentralBeta(alpha: 1, beta: 1, numeratorNoncentrality: 5, denominatorNoncentrality: 2)
        let f = Law.doublyNoncentralF(numerator: 2, denominator: 4, numeratorNoncentrality: 5, denominatorNoncentrality: 2)
        let t = Law.studentT(degreesOfFreedom: 2, noncentrality: 1.5)
        let b0 = try b.density(at: 0)
        let b1 = try b.density(at: 1)
        let f0 = try f.density(at: 0)
        let t0 = try t.density(at: 0)
        #expect(abs(b0 - 2 * exp(-2.5)) < 2e-15)
        #expect(abs(b1 - 3.5 * exp(-1.0)) < 2e-15)
        #expect(abs(f0 - 1.5 * exp(-2.5)) < 2e-15)
        #expect(abs(t0 - exp(-1.125) / sqrt(8)) < 2e-15)
        for (law, lo, hi) in [(b, 0.0, 1.0), (f, 0, .infinity), (t, -.infinity, .infinity)] {
            #expect(try law.quantile(0) == lo)
            #expect(try law.quantile(0, upperTail: true) == hi)
            #expect(try law.quantile(1) == hi)
            #expect(try law.quantile(1, upperTail: true) == lo)
            #expect(try law.tails(at: lo).lower == 0)
            #expect(try law.tails(at: hi).upper == 0)
            #expect(try law.logDensity(at: -.infinity) == -.infinity)
            #expect(throws: ProbabilityError.self) { try law.tails(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.quantile(.nan) }
            #expect(throws: ProbabilityError.self) { try law.quantile(1.1) }
        }
        #expect(try b.logDensity(at: 1.01) == -.infinity)
        #expect(try f.logDensity(at: -1) == -.infinity)
        #expect(try Law.beta(alpha: 0.4, beta: 1.7, noncentrality: 3).logDensity(at: 0) == .infinity)
        #expect(try Law.beta(alpha: 0.4, beta: 1.7, noncentrality: 3).logDensity(at: 1) == -.infinity)
        let invalid: [Law] = [
            .studentT(degreesOfFreedom: 1, noncentrality: .infinity),
            .studentT(degreesOfFreedom: 0, noncentrality: 5),
            .beta(alpha: 0, beta: 1, noncentrality: 3),
            .fisherF(numerator: 1, denominator: .nan, noncentrality: 3),
            .fisherF(numerator: 1, denominator: 1, noncentrality: -0.3),
            .doublyNoncentralBeta(alpha: 1, beta: 1, numeratorNoncentrality: 1, denominatorNoncentrality: -1),
            .doublyNoncentralF(numerator: 1, denominator: 1, numeratorNoncentrality: .nan, denominatorNoncentrality: 0)
        ]
        for law in invalid {
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: -1) }
            #expect(throws: ProbabilityError.self) { try law.cdf(.infinity) }
            #expect(throws: ProbabilityError.self) { try law.quantile(0) }
            #expect(throws: ProbabilityError.self) { try law.moments() }
            #expect(throws: ProbabilityError.self) {
                var rng = SimulationRNG(seed: 1)
                _ = try law.sample(using: &rng)
            }
        }
        let huge = Law.beta(alpha: 3, beta: 2, noncentrality: 1e30)
        #expect(throws: ProbabilityError.self) { try huge.cdf(0.8) }
    }
}
