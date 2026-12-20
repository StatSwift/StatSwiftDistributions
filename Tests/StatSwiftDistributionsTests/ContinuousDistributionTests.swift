import Foundation
import StatSwiftDistributions
import Testing

@Suite("連續分配的密度、左右尾與分位數")
struct ContinuousDistributionTests {
    @Test("與 R stats 的 d、p、q 系列對照，使用率而非尺度")
    func continuousReference() throws {
        typealias Row = (ContinuousDistribution, Double, Double, Double, Double, Double)
        let rows: [Row] = [
            (.normal(mean: -0.4, sd: 2.1), 1.2, -1.951125311040626, -0.252390123025356,
             -1.500321551429047, 0.7012410766868854),
            (.gamma(shape: 2.6, rate: 0.9), 4.3, -2.167565167940101, -0.2073424403436924,
             -1.675264125882558, 3.4995132651684604),
            (.beta(alpha: 0.7, beta: 3.4), 0.73, -2.482404856078564, -0.006501201400943727,
             -5.039017127878862, 0.22004694603333885),
            (.studentT(degreesOfFreedom: 4.5), -2.3, -3.1115918536471954, -3.2753446408274964,
             -0.03853693874766173, 0.5635058039393778),
            (.fisherF(numerator: 3, denominator: 7), 3.25, -2.9461973728526765, -0.0944433791989121,
             -2.4066048551931667, 1.482241674646388),
            (.inverseGamma(shape: 2.4, scale: 1.7), 1.8, -1.886270625011282, -0.16662741614395188,
             -1.874152113394274, 1.1985320096257963),
            (.chiSquare(degreesOfFreedom: 3.7, noncentrality: 8.5), 10, -2.711313486078343,
             -0.8709317973100952, -0.5422498210009364, 14.800267629507829),
            (.chiSquare(degreesOfFreedom: 0.5, noncentrality: 0.3), 0.05, 0.6254006773817202,
             -0.9759543658945141, -0.4729400094200756, 0.6585687893599208),
            (.weibull(shape: 1.6, scale: 3), 1.2, -1.4092150834920214, -1.5792620065578882,
             -0.23083198494515411, 3.369043960793384),
            (.logNormal(logMean: -0.4, logSD: 1.8), 1.5, -2.0123097568908355,
             -0.396402359758509, -1.116987970898862, 1.7227484006328795),
            (.cauchy(location: -0.7, scale: 1.1), 1.8, -3.0589751202607447,
             -0.14149632703328016, -2.0253956051469517, 0.09919678080589678),
            (.logistic(location: -0.7, scale: 1.1), 1.8, -2.5641607862595475,
             -0.09806166686397497, -2.3707889395912476, 0.2320276464259239)
        ]
        for (law,x,d,l,u,q) in rows {
            let density = try law.logDensity(at: x)
            let tails = try law.tails(at: x)
            let quantile = try law.quantile(0.7)
            #expect(abs(density-d) < 1e-12, "\(law)")
            #expect(abs(tails.logLower-l) < 1e-12, "\(law)")
            #expect(abs(tails.logUpper-u) < 1e-12, "\(law)")
            #expect(abs(quantile-q) < 2e-11, "\(law)")
            #expect(abs(tails.lower + tails.upper - 1) < 2e-15)
        }
    }

    @Test("極端上尾要直接求對數機率，分位數直接接受上尾機率")
    func tails() throws {
        let z = ContinuousDistribution.normal()
        let t = try z.tails(at: 44)
        #expect(t.lower == 1 && t.upper == 0)
        #expect(abs(t.logUpper + 972.7036440307367) < 1e-12)
        let q = try z.quantile(1e-95, upperTail: true)
        #expect(abs(q - 20.726452667090253) < 1e-12)
        let g = try ContinuousDistribution.gamma(shape: 3, rate: 1).tails(at: 1000)
        #expect(abs(g.logUpper + 986.875636623927) < 2e-12)
        let scaled = try ContinuousDistribution.studentT(degreesOfFreedom: 1).tails(at: 1e200)
        #expect(abs(scaled.logUpper + log(Double.pi) + 200 * log(10.0)) < 1e-12)
        let tiny = try ContinuousDistribution.beta(alpha: 2, beta: 1).quantile(1e-200)
        #expect(abs(tiny / 1e-100 - 1) < 2e-12)
    }

    @Test("支撐集、端點單側極限與無效參數")
    func boundaries() throws {
        let expLaw = ContinuousDistribution.exponential(rate: 2)
        let beta = ContinuousDistribution.beta(alpha: 1, beta: 3)
        let gamma = ContinuousDistribution.gamma(shape: 0.2, rate: 0.7)
        let d0 = try expLaw.density(at: 0)
        let b0 = try beta.density(at: 0)
        let b1 = try beta.logDensity(at: 1)
        let g0 = try gamma.logDensity(at: 0)
        let gn = try gamma.logDensity(at: -1)
        #expect(d0 == 2 && abs(b0 - 3) < 1e-14)
        #expect(b1 == -.infinity && gn == -.infinity && g0 == .infinity)
        let p = try expLaw.cdf(2)
        #expect(abs(p + exp(-4) - 1) < 1e-15)
        let f = try ContinuousDistribution.fisherF(numerator: 2, denominator: 4).density(at: 0)
        #expect(abs(f - 1) < 1e-14)
        let g = try ContinuousDistribution.chiSquare(degreesOfFreedom: 2, noncentrality: 2).density(at: 0)
        #expect(abs(g - exp(-1) / 2) < 1e-14)
        let laws: [ContinuousDistribution] = [.gamma(shape: 1, rate: 0), .beta(alpha: .nan, beta: 1),
            .normal(sd: -.infinity), .chiSquare(degreesOfFreedom: 3, noncentrality: -1),
            .studentT(degreesOfFreedom: 0), .uniform(lower: 1, upper: 1)]
        for law in laws {
            #expect(throws: ProbabilityError.self) { try law.tails(at: .infinity) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: -4) }
            #expect(throws: ProbabilityError.self) { try law.quantile(0.9) }
        }
        #expect(throws: ProbabilityError.self) { try beta.quantile(-0.1) }
        #expect(throws: ProbabilityError.self) { try gamma.tails(at: .nan) }
    }

    @Test("Pareto、Laplace、均勻與非中央卡方的分位數及動差")
    func moments() throws {
        let p = ContinuousDistribution.pareto(minimum: 2, shape: 3)
        let x = try p.quantile(0.875)
        let moments = try p.moments()
        #expect(abs(x - 4) < 1e-13)
        #expect(moments.mean == 3 && moments.variance == 3)
        let c = try ContinuousDistribution.chiSquare(degreesOfFreedom: 4, noncentrality: 3).moments()
        #expect(c.mean == 7 && c.variance == 20)
        let t = try ContinuousDistribution.studentT(degreesOfFreedom: 1).moments()
        #expect(t.mean == nil && t.variance == nil)
        let uniform = try ContinuousDistribution.uniform(lower: -8, upper: 2).quantile(0.9)
        let laplace = try ContinuousDistribution.laplace(location: 3, scale: 2).quantile(0.25)
        #expect(abs(uniform - 1) < 1e-14)
        #expect(abs(laplace - (3 - 2 * log(2.0))) < 1e-13)
    }
}
