import Foundation
import StatSwiftDistributions
import Testing

@Suite("Tweedie 複合卜瓦松–伽瑪分配")
struct TweedieTests {
    typealias Law = TweedieDistribution

    @Test("四十位數級數的密度與雙尾，參考值由 Validation/references/tweedie.py 產生")
    func reference() throws {
        typealias Row = (Double, Double, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (2, 1, 1.1, 1.3, -1.3669848861339978, -1.003293148783786, -0.45676358994714577),
            (2, 1, 1.5, 1.3, -1.3157871817774548, -0.88219789537635789, -0.53421753254385833),
            (2, 1, 1.9, 1.3, -1.339951921741375, -0.76394556814340959, -0.62703150254713898),
            (0.4, 2.5, 1.5, 0.001, -0.95319645638427401, -0.50532493242627441, -0.92459892137877882),
            (10, 0.3, 1.3, 45, -49.266869478851256, -1.9604887020143663e-22, -49.983678265943641),
            (3, 0.02, 1.7, 2.2, -2.5639397133504291, -4.7617730569162042, -0.0085872002339500338),
            // 平均次數在 1,000 兩側，分別使用級數與反演。
            (1, 2.01e-3, 1.5, 1.05, 1.5422824364855408, -0.1426175885039246, -2.0180498842297209),
            (1, 1.99e-3, 1.5, 1.05, 1.5411856883125818, -0.1412682871031524, -2.0268972025424004),
            (1, 1.99e-3, 1.5, 0.7, -24.355862073229593, -29.651129596126976, -1.3264107536946954e-13)
        ]
        for (mean, dispersion, power, x, density, lower, upper) in rows {
            let law = try Law(mean: mean, dispersion: dispersion, power: power)
            let t = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - density) < 1e-12, "\(law)")
            #expect(abs(t.logLower - lower) < 1e-12, "\(law)")
            #expect(abs(t.logUpper - upper) < 1e-12, "\(law)")
            let useUpper = t.upper < t.lower
            let q = try law.quantile(useUpper ? t.upper : t.lower, upperTail: useUpper)
            #expect(abs(q / x - 1) < 1e-11, "\(law)")
        }
    }

    @Test("原子、次數與金額參數符合定義，金額為指數時回到已知的混合")
    func definition() throws {
        let law = try Law(mean: 3, dispersion: 0.8, power: 1.5)
        #expect(abs(try law.logProbability(of: 0) + sqrt(3) / 0.4) < 1e-14)
        #expect(try law.logProbability(of: 1) == -.infinity)
        #expect(abs(law.severityShape - 1) < 1e-15)
        let product: Double = law.rate * law.severityShape * law.severityScale
        #expect(abs(product - 3) < 1e-14)
        #expect(abs(try law.cdf(0) - exp(-law.rate)) < 1e-16)
        // p = 3/2 時金額為指數，原點密度等於 λe^(−λ)/θ。
        let origin: Double = law.rate * exp(-law.rate) / law.severityScale
        #expect(abs(try law.density(at: 0) - origin) < 1e-15)
        #expect(try Law(mean: 3, dispersion: 0.8, power: 1.7).logDensity(at: 0) == .infinity)
        #expect(try Law(mean: 3, dispersion: 0.8, power: 1.3).logDensity(at: 0) == -.infinity)
    }

    @Test("原子與區間機率相加為一，窄區間接近密度乘以寬度")
    func intervals() throws {
        for law in [try Law(mean: 2, dispersion: 1, power: 1.4), try Law(mean: 2, dispersion: 1e-4, power: 1.4)] {
            let atom = try law.probability(of: 0), t = try law.tails(at: 2)
            let middle = exp(try law.logProbability(after: 0, through: 2))
            let total: Double = atom + middle + t.upper
            #expect(abs(total - 1) < 1e-14)
            #expect(abs(try law.logProbability(after: -1, through: 2) - t.logLower) < 1e-14)
            #expect(try law.logProbability(after: 2, through: 2) == -.infinity)
            let width = 0x1p-30
            let narrow: Double = try law.logProbability(after: 2, through: 2 + width) - log(width)
            let density: Double = try law.logDensity(at: 2 + width / 2)
            #expect(abs(narrow - density) < 1e-10)
            // 靠近原點的窄區間對照寬區間的差。
            let tiny: Double = try law.logProbability(after: 0, through: 1e-9)
            let pieces = try [(0, 1e-10), (1e-10, 1e-9)].map { exp(try law.logProbability(after: $0.0, through: $0.1) - tiny) }
            #expect(tiny == -.infinity || abs(pieces[0] + pieces[1] - 1) < 1e-12)
        }
    }

    @Test("離散參數極小時接近常態，極大次數不需逐項加總")
    func normalLimit() throws {
        let law = try Law(mean: 1, dispersion: 1e-12, power: 1.6)
        #expect(abs(try law.tails(at: 1).upper - 0.5) < 1e-6)
        let z = try law.quantile(0.025, upperTail: true)
        let standardized: Double = (z - 1) * 1e6
        #expect(abs(standardized - 1.959963984540054) < 1e-5)
    }

    @Test("動差、概似與固定種子抽樣")
    func momentsAndSamples() throws {
        let law = try Law(mean: 2, dispersion: 1.5, power: 1.3)
        let m = try law.moments()
        let variance = 1.5 * pow(2, 1.3)
        #expect(m.mean == 2)
        #expect(abs(try #require(m.variance) - variance) < 1e-14)
        var first = SimulationRNG(seed: 2005), second = first
        let xs = try law.sample(count: 20_000, using: &first)
        #expect(try law.sample(count: 5, using: &second) == Array(xs.prefix(5)))
        let average: Double = xs.reduce(0, +) / 20_000
        let spread: Double = 5 * sqrt(variance / 20_000)
        #expect(abs(average - 2) < spread)
        let zero = try law.probability(of: 0)
        let zeros = Double(xs.filter { $0 == 0 }.count) / 20_000
        let zeroSpread: Double = 5 * sqrt(zero * (1 - zero) / 20_000)
        #expect(abs(zeros - zero) < zeroSpread)
        let cut = try law.quantile(0.9)
        let above = Double(xs.filter { $0 > cut }.count) / 20_000
        #expect(abs(above - 0.1) < 0.0107)
        let expected: Double = try 2 * law.logProbability(of: 0) + law.logDensity(at: 1.7)
        #expect(abs(try law.logLikelihood([0, 1.7, 0]) - expected) < 1e-14)
    }

    @Test("支撐集、原子分位數與無效參數")
    func boundaries() throws {
        let law = try Law(mean: 1, dispersion: 2, power: 1.5)
        #expect(try law.cdf(-0.1) == 0)
        #expect(try law.logDensity(at: -0.1) == -.infinity)
        #expect(try law.quantile(0.5 * law.probability(of: 0)) == 0)
        #expect(try law.quantile(1) == .infinity)
        #expect(throws: ProbabilityError.self) { try law.cdf(.nan) }
        #expect(throws: ProbabilityError.self) { try law.quantile(2) }
        for power in [0.0, 1, 2, 3, .nan] {
            #expect(throws: ProbabilityError.self) { try Law(mean: 1, dispersion: 1, power: power) }
        }
        #expect(throws: ProbabilityError.self) { try Law(mean: 0, dispersion: 1, power: 1.5) }
        #expect(throws: ProbabilityError.self) { try Law(mean: 1, dispersion: -1, power: 1.5) }
    }
}
