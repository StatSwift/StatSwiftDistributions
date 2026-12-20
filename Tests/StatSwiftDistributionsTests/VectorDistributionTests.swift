import Foundation
import StatSwiftDistributions
import Testing

@Suite("多元機率分配")
struct VectorDistributionTests {
    @Test("附錄 A.1 與 A.4 共用位置、尺度分解與條件密度梯度")
    func ellipticalDensity() throws {
        let normal = try EllipticalDistribution.normal(mean: [1,2], covariance: [[4,1.2],[1.2,2]])
        let t = try EllipticalDistribution.studentT(degreesOfFreedom: 4.75,
                                                    location: [1,2], scale: [[4,1.2],[1.2,2]])
        let x = [1.3,-0.7]
        let a = try normal.logDensity(at: x), b = try t.logDensity(at: x)
        #expect(abs(a + 5.16282358739954) < 1e-13)
        #expect(abs(b + 5.124452770447414) < 1e-13)
        let q = try normal.mahalanobisSquared(x)
        #expect(abs(q - 4.76890243902439) < 1e-13)
        for law in [normal,t] {
            let score = try law.score(at: x)
            for i in x.indices {
                var u = x, v = x
                u[i] += 1e-5
                v[i] -= 1e-5
                let diff = try (law.logDensity(at: u) - law.logDensity(at: v)) / 2e-5
                #expect(abs(diff - score[i]) < 1e-9)
            }
            var first = SimulationRNG(seed: 3), other = first
            let sample = try law.sample(using: &first), second = try law.sample(using: &other)
            #expect(sample == second)
        }
        let covariance = try #require(t.covariance)
        #expect(abs(covariance[0][1] - 4.75 / 2.75 * 1.2) < 1e-14)
    }

    @Test("一維 t 與常態的兩組密度相同，奇異矩陣會回報錯誤")
    func ellipticalLimits() throws {
        let normal = try EllipticalDistribution.normal(mean: [2], covariance: [[9]])
        let t = try EllipticalDistribution.studentT(degreesOfFreedom: 0.75, location: [2], scale: [[9]])
        let a = try normal.logDensity(at: [-7]), b = try t.logDensity(at: [-7])
        let n = try ContinuousDistribution.normal(mean: 2, sd: 3).logDensity(at: -7)
        let m = try ContinuousDistribution.studentT(degreesOfFreedom: 0.75, location: 2, scale: 3).logDensity(at: -7)
        #expect(abs(a - n) < 1e-14 && abs(b - m) < 1e-14)
        #expect(t.covariance == nil && t.mean == nil)
        #expect(throws: ProbabilityError.self) {
            try EllipticalDistribution.normal(mean: [1,2], covariance: [[2,2],[2,2]])
        }
        #expect(throws: ProbabilityError.self) { try normal.score(at: []) }
    }

    @Test("附錄 A.8 單純形密度、共變異數、邊際與二維貝他對照")
    func dirichletLaw() throws {
        let d = try DirichletDistribution(concentrations: [1.2,2.3,0.5])
        let lp = try d.logDensity(at: [0.3,0.6,0.1])
        #expect(abs(lp - 1.39700383608308787) < 1e-13)
        #expect(abs(d.mean[1] - 2.3/4) < 1e-15)
        #expect(abs(d.covariance[0].reduce(0,+)) < 1e-15)
        let b = try DirichletDistribution(concentrations: [2,3])
        let db = try b.logDensity(at: [0.2,0.8])
        let ref = try ContinuousDistribution.beta(alpha: 2, beta: 3).logDensity(at: 0.2)
        #expect(abs(db - ref) < 1e-14)
        let outside = try d.logDensity(at: [0.2,0.3,0.4])
        #expect(outside == -.infinity)
        var rng = SimulationRNG(seed: 97)
        let x = try d.sample(using: &rng)
        #expect(abs(x.reduce(0,+) - 1) < 1e-14)
        #expect(throws: ProbabilityError.self) { try d.logDensity(at: [0,1,0]) }
        #expect(throws: ProbabilityError.self) { try DirichletDistribution(concentrations: [1,0]) }
    }

    @Test("附錄 A.11 多項質量與 R dmultinom 一致，總和限制使共變異數奇異")
    func multinomialLaw() throws {
        let d = try MultinomialDistribution(trials: 6, probabilities: [0.3,0.5,0.2])
        let lp = try d.logProbability(of: [1,3,2])
        #expect(abs(lp + 2.4079456086518718) < 1e-13)
        let impossible = try d.logProbability(of: [3,3,3])
        #expect(impossible == -.infinity)
        var sum = 0.0
        for i in 0...6 {
            for j in 0...(6-i) { sum += try d.probability(of: [i,j,6-i-j]) }
        }
        #expect(abs(sum - 1) < 1e-13)
        #expect(d.covariance.allSatisfy { abs($0.reduce(0,+)) < 1e-14 })
        var rng = SimulationRNG(seed: 144)
        let x = try d.sample(using: &rng)
        #expect(x.reduce(0,+) == 6)
        let z = try MultinomialDistribution(trials: 2, probabilities: [0,1,0])
        let valid = try z.probability(of: [0,2,0])
        #expect(valid == 1)
        #expect(throws: ProbabilityError.self) { try MultinomialDistribution(trials: 4, probabilities: [0.1,0.8]) }
    }

    @Test("常用分配統一抽樣和概似介面，固定種子可重現")
    func commonInterface() throws {
        let f: [any ContinuousLaw] = [
            ContinuousDistribution.normal(), ContinuousDistribution.gamma(shape: 2, rate: 4),
            ContinuousDistribution.weibull(shape: 1.6, scale: 2.4)
        ]
        var x = SimulationRNG(seed: 180), y = x
        for law in f {
            let values = try law.sample(count: 8, using: &x)
            let again = try law.sample(count: 8, using: &y)
            let sum = try values.map { try law.logDensity(at: $0) }.reduce(0,+)
            let likelihood = try law.logLikelihood(values)
            #expect(values == again)
            #expect(abs(likelihood - sum) < 1e-12)
        }
        let g: any IntegerLaw = CountDistribution.negativeBinomial(successes: 2.5, probability: 0.6)
        let a = try g.sample(count: 5000, using: &x)
        let average = Double(a.reduce(0,+)) / 5000
        #expect(abs(average - 2.5 * 0.4/0.6) < 0.12)
        #expect(throws: ProbabilityError.self) { try g.sample(count: -1, using: &x) }
    }
}
