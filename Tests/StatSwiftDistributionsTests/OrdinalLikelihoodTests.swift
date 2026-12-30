import Foundation
import StatSwiftDistributions
import Testing

@Suite("二元常態矩形與混合邊際")
struct OrdinalLikelihoodTests {
    typealias Cell = BivariateNormalRectangle

    @Test("以 60 位數條件常態積分與邊界公式核對")
    func reference() throws {
        let v = try Cell(lower: [-1.2, 0.3], upper: [0.7, 1.8], correlation: 0.6)
        #expect(abs(v.logProbability + 1.6317644344803768) < 2e-13)
        #expect(abs(v.lowerGradient[0] + 0.09962100796331865) < 2e-13)
        #expect(abs(v.upperGradient[0] - 0.8259656413071255) < 2e-13)
        #expect(abs(v.lowerGradient[1] + 1.3647810606529042) < 2e-13)
        #expect(abs(v.upperGradient[1] - 0.1272377181511896) < 2e-13)
        #expect(abs(v.correlationGradient + 0.3912506751006213) < 2e-13)
        let other = try Cell(lower: [-1.2, 0.3], upper: [0.7, 1.8], correlation: -0.6)
        #expect(abs(other.logProbability + 1.389189558323165) < 2e-13)
        #expect(abs(other.correlationGradient + 0.22106175452809207) < 2e-13)
    }

    @Test("兩尾下溢、相近閾值與接近奇異的象限")
    func tails() throws {
        let a = try Cell(lower: [40, -.infinity], upper: [.infinity, .infinity], correlation: 0.5)
        #expect(a.probability == 0)
        #expect(abs(a.logProbability + 804.6084420137538) < 2e-12)
        #expect(a.correlationGradient == 0)
        #expect(a.upperGradient == [0, 0])
        let b = try Cell(lower: [39, 35], upper: [40, 36], correlation: 0.45)
        #expect(abs(b.logProbability + 959.5967837741467) < 2e-12)
        #expect(abs(b.correlationGradient - 639.946847754298) < 2e-9)
        let c = try Cell(lower: [0.2, -0.7], upper: [0.2000000001, -0.6999999999], correlation: 0.55)
        #expect(abs(c.correlationGradient + 0.18545496590241646) < 1e-11)
        for rho in [0.999999, -0.999999, 0.0] {
            let q = try Cell(lower: [0, 0], upper: [.infinity, .infinity], correlation: rho)
            let expected = 0.25 + asin(rho) / (2 * .pi)
            #expect(abs(q.probability - expected) < 1e-14)
            let slope = exp(q.logProbability) * q.correlationGradient
            #expect(abs(slope * 2 * .pi * sqrt((1 - rho) * (1 + rho)) - 1) < 1e-12)
        }
    }

    @Test("整表的邊際、總機率與導數守恆")
    func ordinalTable() throws {
        for r in [-0.95, 0, 0.7, 0.999999] {
            let rows = try Cell.table(rowThresholds: [0], columnThresholds: [-0.4, 0.8], correlation: r)
            #expect(rows.count == 2 && rows[0].count == 3)
            for row in rows {
                #expect(abs(row.reduce(0.0) { $0 + $1.probability } - 0.5) < 3e-13)
            }
            let first = try ContinuousDistribution.normal().cdf(-0.4)
            #expect(abs(rows[0][0].probability + rows[1][0].probability - first) < 3e-13)
            let gradient = rows.joined().reduce(0.0) { $0 + $1.probability * $1.correlationGradient }
            #expect(abs(gradient) < 1e-11)
            for j in 0..<3 {
                let a = rows[0][j], b = rows[1][j]
                #expect(abs(a.probability * a.upperGradient[0] + b.probability * b.lowerGradient[0]) < 1e-12)
            }
        }
    }

    @Test("數值微分驗證五個對數梯度")
    func differences() throws {
        func evaluate(_ t: [Double]) throws -> Cell {
            try Cell(lower: [t[0], t[1]], upper: [t[2], t[3]], correlation: t[4])
        }
        for r in [-0.8, 0, 0.4] {
            let t = [-0.9, 0.1, 1.8, 0.4, r]
            let v = try evaluate(t)
            let score = v.lowerGradient + v.upperGradient + [v.correlationGradient]
            for i in t.indices {
                var p = t, m = t
                p[i] += 1e-5
                m[i] -= 1e-5
                let fd = try (evaluate(p).logProbability - evaluate(m).logProbability) / 2e-5
                #expect(abs(fd - score[i]) < 5e-9)
            }
        }
    }

    @Test("整數 × 整數與連續 × 整數的觀測概似")
    func copula() throws {
        let law = try EllipticalCopula.gaussian(correlation: [[1, 0.5], [0.5, 1]])
        let coin = FiniteDiscreteDistribution.bernoulli(probability: 0.5)
        let p = try law.logProbability(of: [0, 0], marginals: [coin, coin])
        #expect(abs(p + log(3.0)) < 1e-13)
        let ll = try law.logLikelihood([[1, 1], [1, 0]], marginals: [coin, coin])
        #expect(abs(ll + log(18.0)) < 1e-13)
        let normal = ContinuousDistribution.normal()
        for x in [-1.3, 0.4, 40] {
            let pair = try (0...1).map { k in
                try law.logDensity(continuous: x, discrete: k, continuousMarginal: normal, discreteMarginal: coin)
            }
            let density = try normal.logDensity(at: x)
            #expect(abs(exp(pair[0] - density) + exp(pair[1] - density) - 1) < 2e-12)
            let expected = try normal.tails(at: -x / sqrt(3.0)).logLower
            #expect(abs(pair[0] - density - expected) < 2e-11)
        }
        let mixed = try law.logLikelihood([(0.0, 0), (0.0, 1)], continuousMarginal: normal, discreteMarginal: coin)
        #expect(abs(mixed + log(8 * .pi)) < 2e-13)
        let outside = try law.logProbability(of: [-1, 1], marginals: [coin, coin])
        #expect(outside == -.infinity)
    }

    @Test("獨立時分解，極端跳點使用對數尾，拒絕不合法輸入")
    func boundaries() throws {
        let coin = FiniteDiscreteDistribution.bernoulli(probability: 0.3)
        let independent = try EllipticalCopula.gaussian(correlation: [[1, 0], [0, 1]])
        let v = try independent.logProbability(of: [1, 0], marginals: [coin, coin])
        #expect(abs(v - log(0.21)) < 1e-14)
        let poisson = CountDistribution.poisson(rate: 800)
        let law = try EllipticalCopula.gaussian(correlation: [[1, 0.2], [0.2, 1]])
        let lp = try law.logProbability(of: [0, 0], marginals: [poisson, coin])
        #expect(lp.isFinite && lp <= -800 + 1e-11)
        #expect(throws: ProbabilityError.self) { try Cell(lower: [1, 0], upper: [1, 1], correlation: 0) }
        #expect(throws: ProbabilityError.self) { try Cell(lower: [0, 0], upper: [1, 1], correlation: 1) }
        #expect(throws: ProbabilityError.self) {
            try Cell.table(rowThresholds: [1, 1], columnThresholds: [], correlation: 0)
        }
        let t = try EllipticalCopula.studentT(degreesOfFreedom: 3, correlation: [[1, 0.2], [0.2, 1]])
        #expect(throws: ProbabilityError.self) { try t.logProbability(of: [0, 0], marginals: [coin, coin]) }
    }
}
