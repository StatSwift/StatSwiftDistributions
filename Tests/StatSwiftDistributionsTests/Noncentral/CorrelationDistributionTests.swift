import Foundation
import StatSwiftDistributions
import Testing

@Suite("常態母體的有限樣本相關係數")
struct CorrelationDistributionTests {
    typealias Law = TestStatisticDistribution

    @Test("Fisher 積分與 SciPy 超幾何函數表示的 Pearson 密度、機率和動差對照")
    func pearson() throws {
        typealias Row = (Int, Double, Double, Double, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (3, 0.2, 0.45, -0.9244404514295498, -0.5910152479210695, -0.8069090908518185,
             0.9933427952952283, 0.15787706343264854, 0.48521089859882194),
            (4, -0.7, 0.55, -2.534281945256488, -0.027913466400574027, -3.5925703082578337,
             0.3100612394299386, -0.629333776088465, 0.1690103219568369),
            (8, 0.5, -0.2, -1.774470708798439, -3.3353945175939272, -0.036249690951663874,
             0.8654334532931964, 0.4724694274071387, 0.0945211431372163),
            (20, -0.6, -0.55, 0.801697179265716, -0.43090601376935195, -1.0495935547214543,
             -0.30417251025329484, -0.5896208578788824, 0.023815797390394577),
            (35, 0.84, 0.78, 1.175355482429413, -1.9630816623172265, -0.15131721071402265,
             0.9092494109245592, 0.8362178158540579, 0.002863362434477712),
            (250, 0.85, 0.8, -0.2773998290699414, -5.087715275429486, -0.006191231533112951,
             0.8769589355748044, 0.8495237313359169, 0.0003142522198759101)
        ]
        for (n, rho, x, d, l, u, q, mean, variance) in rows {
            let law = Law.pearsonCorrelation(sampleSize: n, populationCorrelation: rho)
            let density = try law.logDensity(at: x)
            let tails = try law.tails(at: x)
            let quantile = try law.quantile(0.05, upperTail: true)
            let moments = try law.moments()
            let m = try #require(moments.mean)
            let v = try #require(moments.variance)
            #expect(abs(density - d) < 2e-11)
            #expect(abs(tails.logLower - l) < 2e-11)
            #expect(abs(tails.logUpper - u) < 2e-11)
            #expect(abs(quantile - q) < 2e-11)
            #expect(abs(m - mean) < 2e-11)
            #expect(abs(v - variance) < 2e-11)
        }
    }

    @Test("樣本 R² 的負二項混合與直接積分超幾何密度對照")
    func multiple() throws {
        typealias Row = (Int, Int, Double, Double, Double, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (5, 1, 0.25, 0.15, 0.13051439262246106, -1.2086109968237622, -0.3546937138601831,
             0.8857711811399747, 0.38370797809904256, 0.08507376047447379),
            (10, 3, 0.25, 0.4, 0.3970493413808593, -0.9770073938891012, -0.47230377559880177,
             0.8221502075400243, 0.475325919656491, 0.04687964605707254),
            (20, 2, 0.36, 0.75, -1.3192279034841556, -0.011637650776162892, -4.459322862674636,
             0.6722941992584825, 0.4063869671342107, 0.02701344572170758),
            (50, 7, 0.68, 0.7, 1.6266187498241909, -1.0057912784491334, -0.4553201312045752,
             0.8216024691461219, 0.7179937670453869, 0.004963194083057121),
            (350, 5, 0.5, 0.48, 2.093999941256129, -1.4107900125882276, -0.2796484063413137,
             0.5663680282840508, 0.5057512074949635, 0.0014141576042783766)
        ]
        for (n, k, rho2, x, d, l, u, q, mean, variance) in rows {
            let law = Law.multipleRSquared(sampleSize: n, predictors: k, populationRSquared: rho2)
            let density = try law.logDensity(at: x)
            let tails = try law.tails(at: x)
            let quantile = try law.quantile(0.95)
            let moments = try law.moments()
            let m = try #require(moments.mean)
            let v = try #require(moments.variance)
            #expect(abs(density - d) < 2e-11)
            #expect(abs(tails.logLower - l) < 2e-11)
            #expect(abs(tails.logUpper - u) < 2e-11)
            #expect(abs(quantile - q) < 2e-11)
            #expect(abs(m - mean) < 2e-11)
            #expect(abs(v - variance) < 2e-11)
        }
    }

    @Test("單一預測變數的 R² 等於樣本相關係數平方，零相關回到中央貝他")
    func identities() throws {
        let pearson = Law.pearsonCorrelation(sampleSize: 36, populationCorrelation: -0.72)
        let r2 = Law.multipleRSquared(sampleSize: 36, predictors: 1, populationRSquared: 0.72 * 0.72)
        for x in [0.1, 0.45, 0.825, 0.99999] {
            let a = try pearson.tails(at: -x).logLower
            let b = try pearson.tails(at: x).logUpper
            let c = try r2.tails(at: x * x).logUpper
            #expect(abs(c - a - log1p(exp(b - a))) < 2e-10)
        }
        let central = Law.multipleRSquared(sampleSize: 20, predictors: 3)
        let expected = ContinuousDistribution.beta(alpha: 1.5, beta: 8)
        #expect(try central.cdf(0.2) == expected.cdf(0.2))
        let uniform = Law.pearsonCorrelation(sampleSize: 4)
        #expect(try uniform.density(at: 1) == 0.5)
        #expect(try uniform.cdf(-0.5) == 0.25)
        let q = try pearson.quantile(1e-100, upperTail: true)
        let t = try pearson.tails(at: q)
        #expect(abs(t.logUpper - log(1e-100)) < 1e-8)
    }

    @Test("固定種子抽樣、支撐集、端點與無效參數")
    func samplingAndBoundaries() throws {
        let pearson = Law.pearsonCorrelation(sampleSize: 20, populationCorrelation: -0.6)
        let multiple = Law.multipleRSquared(sampleSize: 20, predictors: 2, populationRSquared: 0.36)
        for (law, lower) in [(pearson, -1.0), (multiple, 0.0)] {
            #expect(try law.quantile(0) == lower)
            #expect(try law.quantile(1) == 1)
            #expect(try law.cdf(lower) == 0)
            #expect(try law.cdf(1) == 1)
            #expect(try law.logDensity(at: 1.01) == -.infinity)
            #expect(throws: ProbabilityError.self) { try law.tails(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: .nan) }
            #expect(throws: ProbabilityError.self) { try law.quantile(-0.1) }
            var first = SimulationRNG(seed: 305), second = first
            let x = try law.sample(count: 4_000, using: &first)
            let y = try law.sample(count: 10, using: &second)
            let moments = try law.moments()
            let m = try #require(moments.mean)
            let v = try #require(moments.variance)
            #expect(x.prefix(10).elementsEqual(y))
            #expect(x.allSatisfy { $0 >= lower && $0 <= 1 })
            #expect(abs(x.reduce(0, +) / 4_000 - m) < 6 * sqrt(v / 4_000))
        }
        let d0 = try multiple.density(at: 0)
        #expect(abs(d0 - 8.5 * pow(0.64, 9.5)) < 1e-13)
        let b = Law.multipleRSquared(sampleSize: 5, predictors: 2, populationRSquared: 0.5)
        #expect(abs(try b.density(at: 1) - 3) < 1e-13)
        #expect(try Law.pearsonCorrelation(sampleSize: 3, populationCorrelation: 0.5).logDensity(at: -1) == .infinity)
        let invalid: [Law] = [
            .pearsonCorrelation(sampleSize: 2),
            .pearsonCorrelation(sampleSize: 3, populationCorrelation: 1),
            .pearsonCorrelation(sampleSize: 3, populationCorrelation: .nan),
            .multipleRSquared(sampleSize: 5, predictors: 4),
            .multipleRSquared(sampleSize: 5, predictors: .max),
            .multipleRSquared(sampleSize: .min, predictors: 1),
            .multipleRSquared(sampleSize: 5, predictors: 0),
            .multipleRSquared(sampleSize: 5, predictors: 1, populationRSquared: -0.1),
            .multipleRSquared(sampleSize: 5, predictors: 2, populationRSquared: 1)
        ]
        for law in invalid {
            #expect(throws: ProbabilityError.self) { try law.quantile(1) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: 2) }
            #expect(throws: ProbabilityError.self) { try law.cdf(-1) }
            #expect(throws: ProbabilityError.self) { try law.moments() }
        }
    }
}
