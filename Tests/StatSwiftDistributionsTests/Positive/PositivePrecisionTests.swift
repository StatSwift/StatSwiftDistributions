import Foundation
import StatSwiftDistributions
import Testing

@Suite("正值分配的級數、積分與集中極限")
struct PositivePrecisionTests {
    typealias P = PositiveDistribution
    typealias L = LifetimeDistribution

    @Test("非中央 χ 的大位移與兩側尾端")
    func largeNoncentrality() throws {
        let rows = [
            (2.0, 1_000.0, 1_000.0, -0.9189384082046104, -0.6935462024888845, -0.6927483177860017),
            (4.5, 1_500.0, 1_501.0, -1.4177725467265567, -0.1730894524823084, -1.8392434578980774),
            (2.0, 2_500.0, 2_498.4, -2.1992586156354292, -2.904482982890381, -0.05633451049850873),
            (3.5, 2_000.0, 2_012.0, -72.91146098243726, -1.78990705603376e-33, -75.40314437430243)
        ]
        for (df, shift, x, density, lower, upper) in rows {
            let law = P.noncentralChi(degreesOfFreedom: df, noncentrality: shift)
            let tails = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - density) < 5e-10, "\(law)")
            #expect(abs(tails.logLower - lower) < 5e-10, "\(law)")
            #expect(abs(tails.logUpper - upper) < 5e-10, "\(law)")
        }
    }

    @Test("大自由度半 t 與不對稱的第二類貝他仍可直接求上尾")
    func betaOdds() throws {
        let rows = [
            (1e12, 3.0, -5.914579040925781), (1e12, 5.0, -14.371851213260219),
            (1e12, 20.0, -203.22400815033756), (1e20, 3.0, -5.914579040950404),
            (1e20, 5.0, -14.37185121342878), (1e20, 20.0, -203.22400819053732)
        ]
        for (n, x, upper) in rows {
            let law = P.halfStudentT(degreesOfFreedom: n)
            #expect(abs(try law.tails(at: x).logUpper - upper) < 5e-11)
            #expect(abs(try law.quantile(exp(upper), upperTail: true) - x) < 5e-11)
        }
        let a = P.betaPrime(alpha: 0.5, beta: 1e20)
        let b = P.betaPrime(alpha: 1e20, beta: 0.5)
        #expect(abs(try a.tails(at: 1e-18).logUpper + 102.87988902484489) < 5e-11)
        #expect(abs(try b.tails(at: 1e18).logLower + 102.87988902484489) < 5e-11)
    }

    @Test("時間單位橫跨數百個數量級時，仍保留可表示的壽命動差")
    func rescaledHazards() throws {
        let rows: [(L, Double, Double)] = [
            (.linearFailureRate(rate: 0, slope: 1e-300), sqrt(.pi / 2), 2 - .pi / 2),
            (.generalizedExponential(rate: 0, increment: 1, speed: 1e-300), sqrt(.pi / 2), 2 - .pi / 2),
            (.linearFailureRate(rate: 1e-150, slope: 1e-300), 0.6556795424187985, 0.2587252528158781),
            (.gompertzMakeham(rate: 1e-150, growth: 1e-150, constant: 1e-150), 0.4036526376768059, 0.11243905338535073)
        ]
        for (law, mean, variance) in rows {
            let result = try law.moments()
            #expect(abs((result.mean ?? 0) / 1e150 - mean) < 1e-11, "\(law)")
            #expect(abs((result.variance ?? 0) / 1e300 - variance) < 1e-11, "\(law)")
        }
    }

    @Test("冪次對數常態的小冪次極限，以及無法表示的動差")
    func vanishingPower() throws {
        // power → 0、logSD = √power 時，對數值趨向單位尺度的 Rayleigh。
        let law = P.powerLogNormal(power: 1e-300, logSD: 1e-150)
        let m = try law.moments()
        #expect(abs((m.mean ?? 0) - 4.477051811703694) < 1e-10)
        #expect(abs((m.variance ?? 0) - 17.15650249757297) < 1e-9)
        #expect(throws: ProbabilityError.self) {
            try P.generalizedGamma(shape: 1, power: .leastNonzeroMagnitude).moments()
        }
        #expect(throws: ProbabilityError.self) {
            try P.powerLogNormal(power: 0.25, logSD: 25).moments()
        }
    }

    @Test("Kolmogorov 左右兩個展開式在切換點接合")
    func kolmogorovSeries() throws {
        let rows = [
            (0.08, -180.84328962984657, -189.32104378126357, -6.010566100717243e-83),
            (0.5, -0.44693911054492863, -3.322716486780061, -0.036720787162354884),
            // 切換點附近以 mpmath 90 位數直接微分上尾級數。
            (0.85, 0.41818249412651625, -0.6260853834845483, -0.7650316138168928),
            (1.0, 0.06947807488988572, -0.31471029508275283, -1.3093345359942996),
            (3.0, -14.821946169652055, -3.045995995332983e-8, -17.306852819440056),
            (10.0, -195.61797336532612, -2.767793053473475e-87, -199.30685281944005)
        ]
        let law = P.kolmogorov
        for (x, pdf, l, u) in rows {
            let tails = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - pdf) < 5e-12)
            #expect(abs(tails.logLower / l - 1) < 5e-12)
            #expect(abs(tails.logUpper / u - 1) < 5e-12)
        }
        #expect(abs(try law.cdf(0.85.nextUp) - law.cdf(0.85.nextDown)) < 2e-15)
        #expect(abs(try law.quantile(0.05, upperTail: true) - 1.3580986393225505) < 1e-13)
    }

    @Test("對數常態取冪後的動差、Hoyt 小軸比、串聯指數相近速率")
    func asymmetricModels() throws {
        let rows = [(0.15, 12.263856217515007, 1992.412639398412), (50.0, 0.16127485566374455, 0.0024131013568291886)]
        for (power, mu, variance) in rows {
            let law = P.powerLogNormal(power: power, logMean: -0.3, logSD: 0.7)
            let moments = try law.moments()
            #expect(abs((moments.mean ?? 0) / mu - 1) < 1e-11)
            #expect(abs((moments.variance ?? 0) / variance - 1) < 1e-11)
        }
        let hoyt = P.hoyt(shape: 0.04, spread: 1.35)
        #expect(abs(try hoyt.logDensity(at: 1.35) + 1.0497296417353388) < 2e-12)
        #expect(abs(try hoyt.tails(at: 1.35).logUpper + 1.4057600707928073) < 2e-12)
        let chain = L.hypoexponential(rates: [0.4, 0.4000000001, 1.3])
        #expect(abs(try chain.logDensity(at: 1.35) + 2.569493360491694) < 2e-12)
        #expect(abs(try chain.tails(at: 1.35).logLower + 3.1312230773977876) < 2e-12)
        // 兩個速率只差 1e−10，以 mpmath 90 位數的矩陣指數反解。
        #expect(abs(try chain.quantile(0.73) - 7.310060573374588) < 2e-11)
    }

    @Test("Rice 與非中央 χ 的卜瓦松混合及大位移動差")
    func noncentral() throws {
        let rows: [(P, Double, Double, Double, Double, Double)] = [
            (.rice(noncentrality: 25), 25, -0.9187383729373386, -0.6773123305389463,
             25.02000801929676, 0.9991987143257763),
            (.rice(noncentrality: 1), 50, -1199.4604014927002, -1203.3524350414596,
             1.5485724605511454, 0.6019233344225713),
            (.noncentralChi(degreesOfFreedom: 1.25, noncentrality: 4), 2, -2.998249783506397,
             -0.020673804408039325, 4.032252354632815, 0.9909409485581158),
            (.noncentralChi(degreesOfFreedom: 5.4, noncentrality: 40), 38.5, -2.128882622660605,
             -0.061712056127414164, 40.05497937757973, 0.9986270616627735),
            (.rice(noncentrality: 100), 102.1, -3.1135350201146634, -4.01277202456581,
             100.00500012501876, 0.9999499949986244)
        ]
        for (law, x, density, upper, mean, variance) in rows {
            let moments = try law.moments()
            #expect(abs(try law.logDensity(at: x) - density) < 2e-10, "\(law)")
            #expect(abs(try law.tails(at: x).logUpper - upper) < 2e-10, "\(law)")
            #expect(abs((moments.mean ?? 0) - mean) < 5e-10, "\(law)")
            #expect(abs((moments.variance ?? 0) - variance) < 5e-10, "\(law)")
        }
    }

    @Test("廣義逆高斯的積分與 mpmath 的貝索函數比值、直接積分對照")
    func generalizedInverseGaussian() throws {
        let rows: [(Double, Double, Double, Double, Double, Double)] = [
            (-5, 0.03, 1.7, -28.478305145788516, 0.00374992969145456, 4.686972759925147e-6),
            (4.2, 50, 1.7, -7.358909823861333, 1.0974048692610694, 0.02396276572839761),
            (0, 0.001, 1.7, -0.7716161687200657, 142.3747928689575, 264480.00409343644),
            (-2, 1_000, 2.5, -456.25927163884815, 0.9985018731260561, 0.0009970056175052818),
            (4, 1e-12, 1e12, -0.001753158440869435, 8e12, 1.6e25)
        ]
        for (p, b, x, upper, mean, variance) in rows {
            let law = P.generalizedInverseGaussian(order: p, concentration: b)
            let moments = try law.moments()
            #expect(abs(try law.tails(at: x).logUpper - upper) < 2e-10, "\(law)")
            #expect(abs((moments.mean ?? 0) / mean - 1) < 5e-11, "\(law)")
            #expect(abs((moments.variance ?? 0) / variance - 1) < 5e-10, "\(law)")
        }
    }

    @Test("極窄分配的變異數仍保留有效位數")
    func narrowLaws() throws {
        let rows: [(any ContinuousLaw, Double)] = [
            (P.chi(degreesOfFreedom: 1e20), 0.5),
            (P.nakagami(shape: 1e12, spread: 4), 1e-12),
            (P.generalizedGamma(shape: 1, power: 1e14, scale: 2), 4e-28 * .pi * .pi / 6),
            (P.logLogistic(shape: 1e12), 1e-24 * .pi * .pi / 3),
            (P.foldedNormal(mean: 1e20, sd: 1.3), 1.69),
            (L.frechet(shape: 1e12), 1e-24 * .pi * .pi / 6),
            (L.birnbaumSaunders(shape: 1e-14, scale: 2), 4e-28)
        ]
        for (law, variance) in rows {
            let actual = try #require(law.moments().variance)
            #expect(abs(actual / variance - 1) < 2e-10, "\(law), \(actual)")
        }
    }

    @Test("獨立分配在特殊參數下有相同的密度與雙尾")
    func identities() throws {
        let pairs: [(any ContinuousLaw, any ContinuousLaw)] = [
            (P.hoyt(shape: 1, spread: 2), P.rayleigh()),
            (P.hoyt(shape: 0), P.halfNormal()),
            (P.hoyt(shape: 1e-16), P.halfNormal()),
            (P.powerLogNormal(power: 1), ContinuousDistribution.logNormal()),
            (L.hypoexponential(rates: [1.5]), ContinuousDistribution.exponential(rate: 1.5)),
            (L.hypoexponential(rates: [1.5, 1.5, 1.5]), ContinuousDistribution.gamma(shape: 3, rate: 1.5)),
            (L.hypoexponential(rates: [1.5, 1.5, 1.5.nextUp]), ContinuousDistribution.gamma(shape: 3, rate: 1.5)),
            (P.rice(noncentrality: 0), P.rayleigh()),
            (P.noncentralChi(degreesOfFreedom: 1, noncentrality: 3), P.foldedNormal(mean: 3)),
            (P.noncentralChi(degreesOfFreedom: 2.5, noncentrality: 0), P.chi(degreesOfFreedom: 2.5)),
            (P.nakagami(shape: 0.5), P.halfNormal()),
            (P.foldedNormal(mean: 0), P.halfNormal()),
            (P.halfStudentT(degreesOfFreedom: 1), P.halfCauchy()),
            (P.generalizedInverseGaussian(order: -0.5, concentration: 3), P.inverseGaussian(mean: 1, shape: 3)),
            (P.generalizedInverseGaussian(order: 0.5, concentration: 3), P.reciprocalInverseGaussian(mean: 1, shape: 3)),
            (L.generalizedPareto(shape: 0.25, scale: 2), L.lomax(shape: 4, scale: 8)),
            (L.linearFailureRate(rate: 0, slope: 4), P.rayleigh(scale: 0.5)),
            (L.chen(shape: 1, rate: 2), L.gompertz(rate: 2, growth: 1))
        ]
        for (lhs, rhs) in pairs {
            for x in [0.01, 0.75, 2, 12] {
                let left = try lhs.tails(at: x), right = try rhs.tails(at: x)
                let density = try lhs.logDensity(at: x), expected = try rhs.logDensity(at: x)
                #expect(abs(density - expected) < 2e-11 * max(1, abs(expected)), "\(lhs), \(x)")
                #expect(abs(left.logLower - right.logLower) < 2e-11 * max(1, abs(right.logLower)), "\(lhs), \(x)")
                #expect(abs(left.logUpper - right.logUpper) < 2e-11 * max(1, abs(right.logUpper)), "\(lhs), \(x)")
            }
        }
    }
}
