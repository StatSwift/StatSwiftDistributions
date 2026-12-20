import Foundation
import StatSwiftDistributions
import Testing

@Suite("均勻邊際的相依結構")
struct CopulaTests {
    let r = [[1,0.2,0.4],[0.2,1,-0.2],[0.4,-0.2,1]]
    let point = [0.2,0.7,0.8]

    private func checkSample(_ law: any CopulaLaw, joint: Double? = nil) throws {
        var a = SimulationRNG(seed: 8092), b = a
        let x = try law.sample(count: 4, using: &a), replay = try law.sample(count: 4, using: &b)
        let ll = try law.logLikelihood(x)
        #expect(x == replay && ll.isFinite)
        var m = [Double](repeating: 0, count: law.dimension), s = m, count = 0
        let n = 4500
        for _ in 0..<n {
            let u = try law.sample(using: &a)
            if u.indices.allSatisfy({ u[$0] <= point[$0] }) { count += 1 }
            for i in u.indices {
                m[i] += u[i]
                s[i] += (u[i] - 0.5) * (u[i] - 0.5)
            }
        }
        for i in m.indices {
            #expect(abs(m[i] / Double(n) - 0.5) < 0.025)
            #expect(abs(s[i] / Double(n) - 1.0/12) < 0.008)
        }
        if let joint { #expect(abs(Double(count) / Double(n) - joint) < 0.03) }
        let outside = try law.logDensity(at: [Double](repeating: 1.5, count: law.dimension))
        #expect(outside == -.infinity)
        #expect(throws: ProbabilityError.self) { try law.logDensity(at: [0.1]) }
    }

    @Test("高斯與 t 聯合密度除以邊際密度，對照 SciPy")
    func elliptical() throws {
        let gaussian = try EllipticalCopula.gaussian(correlation: r)
        let t = try EllipticalCopula.studentT(degreesOfFreedom: 4.5, correlation: r)
        let a = try gaussian.logDensity(at: point), b = try t.logDensity(at: point)
        #expect(abs(a + 0.8557634670114336) < 2e-12)
        #expect(abs(b + 0.9734182540979042) < 2e-12)
        #expect(abs(t.kendallsTau[0][1] - 2 / Double.pi * asin(0.2)) < 1e-14)
        try checkSample(gaussian)
        try checkSample(t)
        #expect(throws: ProbabilityError.self) { try EllipticalCopula.gaussian(correlation: [[1,0],[0,2]]) }
        #expect(throws: ProbabilityError.self) { try EllipticalCopula.studentT(degreesOfFreedom: 0, correlation: r) }
    }

    @Test("邊際變換還原多元常態的密度與抽樣")
    func marginals() throws {
        let law = try EllipticalCopula.gaussian(correlation: r)
        let reference = try EllipticalDistribution.normal(mean: [0,0,0], covariance: r)
        let normal = [ContinuousDistribution](repeating: .normal(), count: 3)
        let x = [0.7,-1.5,1.1]
        let delta = try law.logDensity(at: x, marginals: normal) - reference.logDensity(at: x)
        #expect(abs(delta) < 1e-12)
        var a = SimulationRNG(seed: 514), b = a
        let y = try law.sample(marginals: normal, using: &a), z = try reference.sample(using: &b)
        for i in y.indices { #expect(abs(y[i] - z[i]) < 1e-12) }
        let positive = [ContinuousDistribution](repeating: .exponential(rate: 2), count: 3)
        let off = try law.logDensity(at: x, marginals: positive)
        #expect(off == -.infinity)
        #expect(throws: ProbabilityError.self) { try law.logDensity(at: x, marginals: []) }
    }

    @Test("三維 Clayton、Gumbel、Frank 的 CDF 與三次混合偏導數")
    func archimedean() throws {
        let cases: [(ArchimedeanCopula,Double,Double)] = try [
            (.clayton(dimension: 3, theta: 1.7),0.19073728582888125,-1.7209867995099704),
            (.gumbel(dimension: 3, theta: 1.7),0.1803047115474533,-1.0637778332112757),
            (.frank(dimension: 3, theta: 1.7),0.14854170242652187,-0.4662853348730668)
        ]
        for (law,joint,f) in cases {
            let cdf = try law.cdf(point), lp = try law.logDensity(at: point)
            #expect(abs(cdf - joint) < 1e-13)
            #expect(abs(lp - f) < 1e-12)
            let lower = try law.cdf([0,0.1,0.5]), one = try law.cdf([1,0.3,1.5])
            #expect(lower == 0 && abs(one - 0.3) < 1e-13)
            try checkSample(law,joint: joint)
        }
        let flat = try [ArchimedeanCopula.clayton(dimension: 3, theta: 0),
                        ArchimedeanCopula.gumbel(dimension: 3, theta: 1),
                        ArchimedeanCopula.frank(dimension: 3, theta: 0)]
        for law in flat {
            let f = try law.logDensity(at: point), p = try law.cdf(point)
            #expect(f == 0 && abs(p - 0.112) < 1e-14)
        }
        let deep = try ArchimedeanCopula.clayton(dimension: 3, theta: 5)
        let tail = try deep.logDensity(at: [1e-280,1e-270,0.1])
        #expect(tail.isFinite)
        #expect(throws: ProbabilityError.self) { try ArchimedeanCopula.clayton(dimension: 1, theta: 1) }
        #expect(throws: ProbabilityError.self) { try ArchimedeanCopula.gumbel(dimension: 3, theta: 0.5) }
        #expect(throws: ProbabilityError.self) { try ArchimedeanCopula.frank(dimension: 3, theta: -2) }
    }

    @Test("二維相依結構的混合偏導數、邊際與條件反函數法")
    func bivariate() throws {
        let cases: [(BivariateCopula,Double,Double)] = try [
            (.farlieGumbelMorgenstern(theta: -0.7),0.11648,0.1552928844060353),
            (.aliMikhailHaq(theta: -0.7),0.11986301369863014,0.11611347797567685),
            (.plackett(oddsRatio: 1.7),0.15653513775906405,-0.14148280194775326),
            (.joe(theta: 1.7),0.17229612865558758,-0.19091208293321718),
            (.galambos(theta: 1.7),0.19697061801344418,-1.1887504809639953),
            (.huslerReiss(lambda: 1.7),0.14911428623504908,-0.026513820921870896)
        ]
        for (law,joint,f) in cases {
            let cdf = try law.cdf([0.2,0.7]), lp = try law.logDensity(at: [0.2,0.7])
            #expect(abs(cdf - joint) < 1e-13)
            #expect(abs(lp - f) < 1e-12)
            let lower = try law.cdf([-1,0.7]), edge = try law.cdf([0.2,1.5])
            #expect(lower == 0 && edge == 0.2)
            let c = try law.conditionalCDF(0.7, givenFirst: 0.2)
            let difference = try (law.cdf([0.200001,0.7]) - law.cdf([0.199999,0.7])) / 2e-6
            #expect(abs(c - difference) < 1e-9)
            try checkSample(law,joint: joint)
        }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.plackett(oddsRatio: 0) }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.aliMikhailHaq(theta: 2) }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.farlieGumbelMorgenstern(theta: -2) }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.joe(theta: 0.5) }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.galambos(theta: -1) }
        #expect(throws: ProbabilityError.self) { try BivariateCopula.huslerReiss(lambda: .nan) }
    }
}
