import Foundation
import StatSwiftDistributions
import Testing

@Suite("廣義雙曲、常態逆高斯與變異伽瑪分配")
struct GeneralizedHyperbolicTests {
    typealias Law = GeneralizedHyperbolicDistribution

    @Test("直接積分的密度與雙尾，參考值由 Validation/references/generalized_hyperbolic.py 產生")
    func reference() throws {
        typealias Row = (Double, Double, Double, Double, Double, Double, Double, Double, Double)
        // 依序為 λ、α、β、δ、μ、x、對數密度、對數下尾、對數上尾。
        let rows: [Row] = [
            (1.0, 2.0, 0.5, 1.5, 0.3, 1.2, -1.0789914355341334, -0.44720988736828551, -1.0200128409334585),
            (-0.5, 2.0, 0.5, 1.5, 0.3, 1.2, -1.0548101376827549, -0.2936899519057461, -1.3684843012939078),
            (-0.5, 0.7, -0.3, 0.2, 0.0, -9.0, -9.4226482659023074, -8.8159148707931673, -0.00014836417130659247),
            (2.3, 1.5, -0.8, 0.4, 0.0, 1.0, -3.1446782103897024, -0.025591498414383201, -3.6782635366630914),
            (-3.5, 1.0, 0.9, 2.0, 0.0, 15.0, -12.057489389422152, -1.5690730763986384e-5, -11.062448262516509),
            (0.0, 1.0, 0.0, 1.0, 0.0, 2.5, -3.5111659196537009, -0.024442784413522628, -3.7236167212206879),
            (1.0, 40.0, 30.0, 20.0, -1.0, 25.0, -4.1403770232816173, -0.0083465536130557606, -4.7900769403734325),
            (0.3, 1.0, 0.2, 0.01, 0.0, 0.05, 0.3448094131656381, -0.5812307373622845, -0.81918603271906576),
            (-0.5, 5.0, 4.9, 3.0, 0.0, 60.0, -8.5475540296800094, -0.0016572917716772961, -6.4033990031870556),
            (1.7, 2.0, 0.6, 0.0, 0.5, 2.5, -2.2462097735090334, -0.094494159296378227, -2.4060923123523577),
            (4.0, 3.0, -1.0, 0.0, 0.0, -6.0, -6.9420751481416594, -7.4042198994541625, -0.00060886409087361625)
        ]
        for (order, alpha, beta, delta, mu, x, density, lower, upper) in rows {
            let law = try Law(order: order, steepness: alpha, asymmetry: beta, scale: delta, location: mu)
            let t = try law.tails(at: x)
            #expect(abs(try law.logDensity(at: x) - density) < 1e-12, "\(law)")
            #expect(abs(t.logLower - lower) < 1e-12, "\(law)")
            #expect(abs(t.logUpper - upper) < 1e-12, "\(law)")
            let useUpper = t.upper < t.lower
            let q = try law.quantile(useUpper ? t.upper : t.lower, upperTail: useUpper)
            #expect(abs(q - x) < 1e-11 * abs(x), "\(law)")
        }
    }

    @Test("階數為 1 的變異伽瑪是非對稱拉普拉斯，含深尾")
    func laplace() throws {
        let law = try Law(order: 1, steepness: 2, asymmetry: 0.5, scale: 0)
        // 右側速率 α−β = 1.5，左側速率 α+β = 2.5，右側機率 (α+β)/(2α)。
        for x in [1e-8, 0.1, 1, 30, 400] {
            let right: Double = log(2.5 / 4) - 1.5 * x
            #expect(abs(try law.tails(at: x).logUpper - right) < 1e-12 * max(1, abs(right)))
            #expect(abs(try law.logDensity(at: x) - right - log(1.5)) < 1e-12 * max(1, abs(right)))
            let left: Double = log(1.5 / 4) - 2.5 * x
            #expect(abs(try law.tails(at: -x).logLower - left) < 1e-12 * max(1, abs(left)))
        }
        #expect(abs(try law.density(at: 0) - 0.9375) < 1e-14)
        #expect(abs(try law.quantile(1e-200, upperTail: true) - (log(0.625) + 200 * log(10)) / 1.5) < 1e-10)
    }

    @Test("常態逆高斯的密度公式、動差與加法封閉性的動差")
    func inverseGaussian() throws {
        let law = try Law.normalInverseGaussian(steepness: 3, asymmetry: 1, scale: 2, location: -0.5)
        let gamma = sqrt(8.0), m = try law.moments()
        #expect(law.order == -0.5)
        #expect(abs(m.mean! - (-0.5 + 2 / gamma)) < 1e-12)
        #expect(abs(m.variance! - 2 * 9 / (gamma * gamma * gamma)) < 1e-12)
        // 位置與尺度變換：X/c 的參數為 (cα, cβ, δ/c, μ/c)。
        let scaled = try Law.normalInverseGaussian(steepness: 3e6, asymmetry: 1e6, scale: 2e-6, location: -0.5e-6)
        for x in [-3.0, 0.2, 4] {
            #expect(abs(try scaled.tails(at: x * 1e-6).logUpper - law.tails(at: x).logUpper) < 1e-11)
            #expect(abs(try scaled.logDensity(at: x * 1e-6) - law.logDensity(at: x) - log(1e6)) < 1e-11)
        }
    }

    @Test("變異伽瑪的時間變更參數、原點密度與動差")
    func varianceGamma() throws {
        let law = try Law.varianceGamma(standardDeviation: 0.2, drift: -0.1, timeVariance: 0.5, location: 0.03)
        let m = try law.moments()
        #expect(abs(m.mean! + 0.07) < 1e-14)
        #expect(abs(m.variance! - (0.04 + 0.01 * 0.5)) < 1e-14)
        #expect(abs(law.order - 2) < 1e-15)
        let near = try law.logDensity(at: 0.03 + 1e-9)
        #expect(abs(try law.logDensity(at: 0.03) - near) < 1e-6)
        let peaked = try Law.varianceGamma(standardDeviation: 1, timeVariance: 2)
        #expect(try peaked.logDensity(at: 0) == .infinity)
        #expect(abs(try peaked.cdf(0) - 0.5) < 1e-14)
        // G 為一自由度卡方時，X 是兩個獨立標準常態的乘積。
        let product = try ProductNormalDistribution(means: (0, 0), standardDeviations: (1, 1))
        for x in [0.01, 1, 6] {
            #expect(abs(try peaked.logDensity(at: x) - product.logDensity(at: x)) < 1e-10)
            #expect(abs(try peaked.tails(at: x).logUpper - product.tails(at: x).logUpper) < 1e-10)
        }
    }

    @Test("α 與 δ 同時增大時趨近常態")
    func normalLimit() throws {
        let law = try Law.normalInverseGaussian(steepness: 1e6, scale: 4e6)
        for x in [-9.0, -1, 0, 3] {
            let normal = try ContinuousDistribution.normal(sd: 2).tails(at: x)
            #expect(abs(try law.tails(at: x).logUpper - normal.logUpper) < 1e-9)
        }
        #expect(abs(try law.quantile(0.975) - 3.919927969080108) < 1e-9)
    }

    @Test("固定種子抽樣")
    func samples() throws {
        for law in [
            try Law(order: 1, steepness: 2, asymmetry: 1, scale: 1),
            try Law.varianceGamma(standardDeviation: 1, drift: 0.5, timeVariance: 0.8)
        ] {
            var first = SimulationRNG(seed: 1977), second = first
            let xs = try law.sample(count: 20_000, using: &first)
            #expect(try law.sample(count: 5, using: &second) == Array(xs.prefix(5)))
            for p in [0.05, 0.5, 0.95] {
                let cut = try law.quantile(p)
                let below = Double(xs.filter { $0 <= cut }.count) / 20_000
                #expect(abs(below - p) < 5 * sqrt(p * (1 - p) / 20_000))
            }
        }
    }

    @Test("邊界與無效參數")
    func boundaries() throws {
        let law = try Law(order: 1, steepness: 2, scale: 1)
        #expect(try law.quantile(0) == -.infinity)
        #expect(try law.quantile(1) == .infinity)
        #expect(try law.tails(at: .infinity).upper == 0)
        #expect(throws: ProbabilityError.self) { try law.cdf(.nan) }
        #expect(throws: ProbabilityError.self) { try Law(order: 1, steepness: 1, asymmetry: 1, scale: 1) }
        #expect(throws: ProbabilityError.self) { try Law(order: 1, steepness: 1, asymmetry: .nan, scale: 1) }
        #expect(throws: ProbabilityError.self) { try Law(order: -0.5, steepness: 1, scale: 0) }
        #expect(throws: ProbabilityError.self) { try Law(order: 1, steepness: 1, scale: -1) }
        #expect(throws: ProbabilityError.self) { try Law.varianceGamma(standardDeviation: 1, timeVariance: 0) }
    }
}
