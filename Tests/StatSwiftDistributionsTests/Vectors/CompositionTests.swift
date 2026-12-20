import Foundation
import StatSwiftDistributions
import Testing

@Suite("正象限與單純形分配")
struct CompositionTests {
    let x = [0.2,0.3,0.5]
    let a = [0.8,1.3,2.4]
    let mu = [0.5,-0.2]
    let scale = [[1.3,0.35],[0.35,0.8]]

    @Test("對數常態與邏輯斯常態含變數變換的雅可比")
    func transformedNormals() throws {
        let y = try MultivariateLogNormalDistribution(logMean: mu, logCovariance: scale)
        let z = try LogisticNormalDistribution(logRatioMean: mu, logRatioCovariance: scale)
        let ly = try y.logDensity(at: [0.2,0.3]), lz = try z.logDensity(at: x)
        #expect(abs(ly + 0.8275510475105268) < 1e-13)
        #expect(abs(lz - 0.9367205872262616) < 1e-13)
        #expect(abs(y.mean[0] - exp(1.15)) < 1e-13)
        #expect(abs(y.covariance[0][1] - exp(1.35) * expm1(0.35)) < 1e-13)
        let boundary = try y.logDensity(at: [1,0])
        let wrongSum = try z.logDensity(at: [0.1,0.1,0.2])
        #expect(boundary == -.infinity && wrongSum == -.infinity)
        #expect(throws: ProbabilityError.self) { try z.logDensity(at: [1,0]) }
        #expect(throws: ProbabilityError.self) {
            try MultivariateLogNormalDistribution(logMean: [0], logCovariance: [[0]])
        }
        #expect(throws: ProbabilityError.self) {
            try LogisticNormalDistribution(logRatioMean: [0], logRatioCovariance: scale)
        }
        var first = SimulationRNG(seed: 10), second = first
        let draw = try z.sample(using: &first)
        let ref = try EllipticalDistribution.normal(mean: mu, covariance: scale).sample(using: &second)
        #expect(abs(draw.reduce(0,+) - 1) < 1e-14)
        #expect(abs(log(draw[1]/draw[2]) - ref[1]) < 1e-13)
    }

    @Test("廣義 Dirichlet 逐段取條件比例，可退化為 Dirichlet")
    func generalizedDirichlet() throws {
        let law = try GeneralizedDirichletDistribution(alpha: [0.8,1.3], beta: [4.1,8.5])
        let f = try law.logDensity(at: x)
        #expect(abs(f + 0.09576711237091962) < 1e-13)
        let same = try GeneralizedDirichletDistribution(alpha: [0.8,1.3], beta: [3.7,2.4])
        let dir = try DirichletDistribution(concentrations: a)
        let diff = try same.logDensity(at: x) - dir.logDensity(at: x)
        #expect(abs(diff) < 1e-13)
        for i in a.indices {
            #expect(abs(same.mean[i] - dir.mean[i]) < 1e-14)
            for j in a.indices {
                #expect(abs(same.covariance[i][j] - dir.covariance[i][j]) < 1e-14)
            }
        }
        let outside = try law.logDensity(at: [0.1,0.2,0.3])
        let edge = try law.logDensity(at: [0,0.2,0.8])
        #expect(outside == -.infinity && edge == -.infinity)
        #expect(throws: ProbabilityError.self) { try law.logDensity(at: [0,0,.infinity]) }
        #expect(throws: ProbabilityError.self) { try GeneralizedDirichletDistribution(alpha: [1], beta: [2,3]) }
        #expect(throws: ProbabilityError.self) { try GeneralizedDirichletDistribution(alpha: [0], beta: [1]) }
    }

    @Test("貝他 Liouville 徑向變換與反 Dirichlet 比例變換")
    func radial() throws {
        let b = try BetaLiouvilleDistribution(concentrations: a, radialAlpha: 2.4, radialBeta: 4.1)
        let v = try InvertedDirichletDistribution(concentrations: a, denominatorShape: 4.5)
        let lb = try b.logDensity(at: x.map { $0 * 0.75 })
        let lv = try v.logDensity(at: x)
        #expect(abs(lb - 0.585304334549485) < 1e-13)
        #expect(abs(lv - 0.6420872039275989) < 1e-13)
        let d = try InvertedDirichletDistribution(concentrations: a, denominatorShape: 1)
        #expect(d.mean == nil && d.covariance == nil)
        let far = try v.logDensity(at: [1e308,1e308,1e307])
        #expect(far.isFinite)
        let outside = try b.density(at: [0.7,0.2,0.4])
        let negative = try v.density(at: [0.5,-1,0.1])
        #expect(outside == 0 && negative == 0)
        #expect(throws: ProbabilityError.self) {
            try BetaLiouvilleDistribution(concentrations: [0,2], radialAlpha: 2, radialBeta: 3)
        }
        #expect(throws: ProbabilityError.self) {
            try InvertedDirichletDistribution(concentrations: a, denominatorShape: -1)
        }
    }

    @Test("連續向量的抽樣、共變異數和對數概似")
    func sampling() throws {
        let g = try GeneralizedDirichletDistribution(alpha: [0.8,1.3], beta: [4.1,8.5])
        let b = try BetaLiouvilleDistribution(concentrations: a, radialAlpha: 2.4, radialBeta: 4.1)
        let v = try InvertedDirichletDistribution(concentrations: a, denominatorShape: 13)
        let l = try MultivariateLogNormalDistribution(logMean: mu, logCovariance: [[0.2,0.1],[0.1,0.3]])
        let mean = try #require(v.mean), cov = try #require(v.covariance)
        let cases: [(any VectorLaw,[Double],[[Double]])] = [
            (g,g.mean,g.covariance), (b,b.mean,b.covariance), (v,mean,cov), (l,l.mean,l.covariance)
        ]
        for (law,m,c) in cases {
            var first = SimulationRNG(seed: 412), second = first
            let s = try law.sample(count: 4, using: &first)
            let repeatDraws = try law.sample(count: 4, using: &second)
            let ll = try law.logLikelihood(s)
            #expect(s == repeatDraws && ll.isFinite)
            var total = 0.0, cross = 0.0, squares = 0.0
            for _ in 0..<10_000 {
                let draw = try law.sample(using: &first)
                let e = draw[0] - m[0]
                total += e
                cross += e * (draw[1] - m[1])
                squares += e * e
            }
            #expect(abs(total) < 600 * sqrt(c[0][0]))
            #expect(abs(cross / 10_000 - c[0][1]) < 0.1 * sqrt(c[0][0] * c[1][1]))
            #expect(abs(squares / 10_000 - c[0][0]) < 0.14 * c[0][0])
        }
    }
}
