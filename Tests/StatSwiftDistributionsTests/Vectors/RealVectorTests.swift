import Foundation
import StatSwiftDistributions
import Testing

@Suite("偏態、徑向與共同衝擊分配")
struct RealVectorTests {
    let mu = [0.5,-0.2]
    let scale = [[1.3,0.35],[0.35,0.8]]
    let x = [0.1,0.2]

    private func checkSample(_ law: any VectorLaw, mean: [Double], covariance: [[Double]]) throws {
        var first = SimulationRNG(seed: 327), second = first
        let s = try law.sample(count: 4, using: &first)
        let replay = try law.sample(count: 4, using: &second)
        let value = try law.logLikelihood(s)
        #expect(s == replay && value.isFinite)
        var sum = 0.0, variance = 0.0, cross = 0.0
        let n = 10_000
        for _ in 0..<n {
            let y = try law.sample(using: &first)
            let a = y[0] - mean[0]
            sum += a
            variance += a * a
            cross += a * (y[1] - mean[1])
        }
        #expect(abs(sum / Double(n)) < 6 * sqrt(covariance[0][0] / Double(n)))
        #expect(abs(variance / Double(n) - covariance[0][0]) < 0.1 * covariance[0][0])
        #expect(abs(cross / Double(n) - covariance[0][1]) < 0.1 * sqrt(covariance[0][0] * covariance[1][1]))
    }

    @Test("多元偏態常態與偏態 t 的尺度、選擇機率及動差")
    func skew() throws {
        let normal = try SkewEllipticalDistribution.normal(location: mu, scale: scale, slant: [2,-1.25])
        let t = try SkewEllipticalDistribution.studentT(degreesOfFreedom: 8.5, location: mu,
                                                       scale: scale, slant: [2,-1.25])
        let nPDF = try normal.logDensity(at: x), tPDF = try t.logDensity(at: x)
        #expect(abs(nPDF + 3.6119280660895003) < 2e-13)
        #expect(abs(tPDF + 3.689882171946161) < 2e-13)
        for law in [normal,t] {
            try checkSample(law, mean: #require(law.mean), covariance: #require(law.covariance))
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: [.nan,0]) }
        }
        let zero = try SkewEllipticalDistribution.studentT(degreesOfFreedom: 0.7, location: mu,
                                                          scale: scale, slant: [0,0])
        let ref = try EllipticalDistribution.studentT(degreesOfFreedom: 0.7, location: mu, scale: scale)
        let delta = try zero.logDensity(at: x) - ref.logDensity(at: x)
        #expect(abs(delta) < 1e-13 && zero.mean == nil && zero.covariance == nil)
        #expect(throws: ProbabilityError.self) {
            try SkewEllipticalDistribution.normal(location: mu, scale: scale, slant: [0])
        }
    }

    @Test("徑向積分對照三種白化後具球對稱的分配")
    func radial() throws {
        let power = try RadialDistribution.powerExponential(location: mu, scale: scale, power: 1.6)
        let pearson = try RadialDistribution.pearsonII(location: mu, scale: scale, shape: 2.3)
        let slash = try RadialDistribution.slash(location: mu, scale: scale, shape: 5.5)
        let cases = [(power,-2.374762535054724),(pearson,-1.1397489790521198),(slash,-2.296850541533407)]
        for (law,reference) in cases {
            let y = try law.logDensity(at: x)
            #expect(abs(y - reference) < 5e-12)
            try checkSample(law, mean: #require(law.mean), covariance: #require(law.covariance))
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: []) }
        }
        let atCenter = try slash.logDensity(at: mu), far = try slash.logDensity(at: [1e200,1e200])
        let outside = try pearson.logDensity(at: [5,6])
        #expect(abs(atCenter + 2.104980645186479) < 1e-14 && far.isFinite && outside == -.infinity)
        let normal = try RadialDistribution.powerExponential(location: mu, scale: scale, power: 2)
        let reference = try EllipticalDistribution.normal(mean: mu, covariance: scale)
        let delta = try normal.logDensity(at: x) - reference.logDensity(at: x)
        #expect(abs(delta) < 1e-13)
        let heavy = try RadialDistribution.slash(location: mu, scale: scale, shape: 1)
        #expect(heavy.mean == nil && heavy.covariance == nil)
        #expect(throws: ProbabilityError.self) { try RadialDistribution.slash(location: mu, scale: scale, shape: 0) }
        #expect(throws: ProbabilityError.self) { try RadialDistribution.pearsonII(location: mu, scale: scale, shape: -1) }
        #expect(throws: ProbabilityError.self) {
            try RadialDistribution.powerExponential(location: mu, scale: scale, power: .nan)
        }
    }

    @Test("Marshall–Olkin 對角奇異成分與兩側連續成分加總為一")
    func commonShock() throws {
        let law = try MarshallOlkinExponentialDistribution(firstRate: 2, secondRate: 3, sharedRate: 1)
        let left = try law.density(at: [0.2,0.3]), right = try law.density(at: [0.3,0.2])
        let line = try law.density(at: [0.3,0.3])
        #expect(abs(left - 8 * exp(-1.6)) < 1e-14)
        #expect(abs(right - 9 * exp(-1.5)) < 1e-14)
        #expect(abs(line - exp(-1.8)) < 1e-14)
        let cdf = try law.cdf([0.2,0.3]), survival = try law.survival([0.2,0.3])
        let target = 1 - exp(-0.6) - exp(-1.2) + exp(-1.6)
        #expect(abs(cdf - target) < 1e-14 && abs(survival - exp(-1.6)) < 1e-14)
        let impossible = try law.density(at: [-1,0.3])
        #expect(impossible == 0 && law.tieProbability == 1.0/6)
        try checkSample(law, mean: law.mean, covariance: law.covariance)
        var rng = SimulationRNG(seed: 872)
        let sample = try law.sample(count: 8_000, using: &rng)
        let ties = sample.filter { $0[0] == $0[1] }.count
        #expect(abs(Double(ties) / 8_000 - law.tieProbability) < 0.02)
        #expect(throws: ProbabilityError.self) { try law.logDensity(at: [0]) }
        #expect(throws: ProbabilityError.self) {
            try MarshallOlkinExponentialDistribution(firstRate: 0, secondRate: 1, sharedRate: 0)
        }
    }
}
