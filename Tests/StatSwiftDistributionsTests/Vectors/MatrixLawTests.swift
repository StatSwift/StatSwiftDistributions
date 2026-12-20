import Foundation
import StatSwiftDistributions
import Testing

@Suite("對稱矩陣、矩形矩陣與相關矩陣的分配")
struct MatrixLawTests {
    let scale = [[2.0,-0.6],[-0.6,1.4]]
    let x = [[3.0,0.4],[0.4,4.5]]
    let location = [[0.3,-1.0,2],[0.2,2,3]]
    let columns = [[1.2,0.5,-0.2],[0.5,1.1,0.25],[-0.2,0.25,2.4]]

    @Test("SciPy Wishart 與逆 Wishart 對數密度、動差及奇異邊界")
    func wishartValues() throws {
        let w = try WishartDistribution.wishart(degreesOfFreedom: 7.25, scale: scale)
        let v = try WishartDistribution.inverseWishart(degreesOfFreedom: 7.25, scale: scale)
        let lw = try w.logDensity(at: x), lv = try v.logDensity(at: x)
        #expect(abs(lw + 8.282019853929246) < 2e-13)
        #expect(abs(lv + 18.307560052162728) < 2e-13)
        #expect(w.mean?[0][0] == 14.5)
        let m = try #require(v.mean)
        #expect(abs(m[0][1] + 0.6 / 4.25) < 1e-14)
        let cw = try #require(try w.covariance(between: (0,1), and: (1,0)))
        let cv = try #require(try v.covariance(between: (0,1), and: (1,0)))
        #expect(abs(cw - 22.91) < 1e-13)
        #expect(abs(cv - 0.06631882) < 1e-8)
        let near = try WishartDistribution.inverseWishart(degreesOfFreedom: 2, scale: scale)
        #expect(near.mean == nil)
        let missing = try near.covariance(between: (0,1), and: (0,1))
        #expect(missing == nil)
        for law in [w,v] {
            let singular = try law.density(at: [[1,1],[1,1]])
            let asymmetric = try law.density(at: [[1,0],[0.2,1]])
            #expect(singular == 0 && asymmetric == 0)
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: [[1]]) }
            #expect(throws: ProbabilityError.self) { try law.logDensity(at: [[.nan,0],[0,1]]) }
            #expect(throws: ProbabilityError.self) { try law.covariance(between: (2,0), and: (0,1)) }
        }
        #expect(throws: ProbabilityError.self) {
            try WishartDistribution.wishart(degreesOfFreedom: 1, scale: scale)
        }
        #expect(throws: ProbabilityError.self) {
            try WishartDistribution.inverseWishart(degreesOfFreedom: 5, scale: [[1,1],[1,1]])
        }
    }

    @Test("一階 Wishart、逆 Wishart、矩陣貝他可還原一維密度")
    func scalarMatrix() throws {
        let w = try WishartDistribution.wishart(degreesOfFreedom: 3.25, scale: [[2]])
        let v = try WishartDistribution.inverseWishart(degreesOfFreedom: 3.25, scale: [[2]])
        let b = try MatrixBetaDistribution.typeI(dimension: 1, alpha: 0.2, beta: 0.3)
        let c = try MatrixBetaDistribution.typeII(dimension: 1, alpha: 0.2, beta: 0.3)
        let beta = ContinuousDistribution.beta(alpha: 0.2, beta: 0.3)
        for t in [1e-8,0.35,0.95] {
            let dw = try w.logDensity(at: [[t]]) - ContinuousDistribution.gamma(shape: 1.625, rate: 0.25).logDensity(at: t)
            let dv = try v.logDensity(at: [[t]]) - ContinuousDistribution.inverseGamma(shape: 1.625, scale: 1).logDensity(at: t)
            let db = try b.logDensity(at: [[t]]) - beta.logDensity(at: t)
            let dc = try c.logDensity(at: [[t]]) - beta.logDensity(at: t/(1+t)) + 2 * log1p(t)
            #expect(abs(dw) < 2e-13 && abs(dv) < 5e-8)
            #expect(abs(db) < 2e-13 && abs(dc) < 2e-13)
        }
        let variance = try #require(try b.covariance(between: (0,0), and: (0,0)))
        #expect(abs(variance - 0.16) < 1e-14 && c.mean == nil)
        let large = try WishartDistribution.wishart(degreesOfFreedom: 1e12, scale: [[1]])
        let delta = try large.logDensity(at: [[1e12]]) - ContinuousDistribution.gamma(
            shape: 5e11, rate: 0.5).logDensity(at: 1e12)
        #expect(abs(delta) < 1e-11)
    }

    @Test("矩陣常態與矩陣 t 的列、欄尺度和轉置")
    func rectangularValues() throws {
        let n = try MatrixVariateDistribution.normal(mean: location, rowCovariance: scale, columnCovariance: columns)
        let t = try MatrixVariateDistribution.studentT(degreesOfFreedom: 7.25, location: location,
                                                       rowScale: scale, columnScale: columns)
        let y = [[1.2,-0.5,2.5],[-0.4,2.5,3.6]]
        let ln = try n.logDensity(at: y), lt = try t.logDensity(at: y)
        #expect(abs(ln + 8.291962309708063) < 2e-13)
        #expect(abs(lt + 8.1967088088894) < 2e-13)
        let transposed = try MatrixVariateDistribution.studentT(degreesOfFreedom: 7.25,
            location: [[0.3,0.2],[-1,2],[2,3]], rowScale: columns, columnScale: scale)
        let ltt = try transposed.logDensity(at: [[1.2,-0.4],[-0.5,2.5],[2.5,3.6]])
        #expect(abs(lt - ltt) < 2e-13)
        let cov = try #require(try t.covariance(between: (0,1), and: (1,2)))
        #expect(abs(cov + 0.15 * 7.25 / 5.25) < 1e-14)
        let c = try MatrixVariateDistribution.studentT(degreesOfFreedom: 0.5, location: [[0,0]],
                                                       rowScale: [[1]], columnScale: scale)
        let ref = try EllipticalDistribution.studentT(degreesOfFreedom: 0.5, location: [0,0], scale: scale)
        let missing = try c.covariance(between: (0,1), and: (0,0))
        #expect(c.mean == nil && missing == nil)
        for z in [[-0.25,0.6],[1e200,-1e200]] {
            let delta = try c.logDensity(at: [z]) - ref.logDensity(at: z)
            #expect(abs(delta) < 2e-12)
        }
        #expect(throws: ProbabilityError.self) { try n.logDensity(at: [[1,2],[1,2,3]]) }
        #expect(throws: ProbabilityError.self) {
            try MatrixVariateDistribution.normal(mean: [[1]], rowCovariance: scale, columnCovariance: columns)
        }
        #expect(throws: ProbabilityError.self) {
            try MatrixVariateDistribution.studentT(degreesOfFreedom: 0, location: location,
                                                    rowScale: scale, columnScale: columns)
        }
    }

    @Test("矩陣貝他兩類的正規化、支撐集及動差")
    func betaValues() throws {
        let a = try MatrixBetaDistribution.typeI(dimension: 2, alpha: 2.5, beta: 4)
        let b = try MatrixBetaDistribution.typeII(dimension: 2, alpha: 2.5, beta: 4)
        let y = [[0.2,0.1],[0.1,0.6]]
        let la = try a.logDensity(at: y), lb = try b.logDensity(at: y)
        #expect(abs(la - 1.4650405507193547) < 2e-13)
        #expect(abs(lb - 0.18682693109621695) < 2e-13)
        let outside = try a.logDensity(at: x)
        #expect(outside == -.infinity)
        #expect(a.mean?[0][0] == 2.5 / 6.5 && b.mean?[1][1] == 1)
        let light = try MatrixBetaDistribution.typeII(dimension: 2, alpha: 1, beta: 2)
        let missing = try light.covariance(between: (1,0), and: (1,0))
        #expect(light.mean != nil && missing == nil)
        #expect(throws: ProbabilityError.self) {
            try MatrixBetaDistribution.typeI(dimension: 2, alpha: 0.5, beta: 1)
        }
        #expect(throws: ProbabilityError.self) { try b.logDensity(at: [[0]]) }
    }

    @Test("LKJ 以嚴格下三角元素為座標，低維常數可解析求得")
    func lkjValues() throws {
        let r = try LKJDistribution(dimension: 3, shape: 1.7)
        let y = [[1,0.5,0.3],[0.5,1,-0.4],[0.3,-0.4,1]]
        let f = try r.logDensity(at: y)
        #expect(abs(f + 1.5259023092306578) < 2e-13)
        let flat = try LKJDistribution(dimension: 2, shape: 1)
        let u = try flat.density(at: [[1,0.8],[0.8,1]])
        let v = try flat.density(at: [[1,1],[1,1]])
        let z = try flat.density(at: [[1,0],[0,1.1]])
        #expect(abs(u - 0.5) < 1e-14 && v == 0 && z == 0)
        #expect(r.mean == [[1,0,0],[0,1,0],[0,0,1]])
        var rng = SimulationRNG(seed: 321), again = rng
        let l = try r.sampleCholeskyFactor(using: &rng)
        let m = try r.sample(using: &again)
        let delta = try r.logDensityOfCholeskyFactor(at: l) - r.logDensity(at: m)
        #expect(abs(delta - log(l[1][1])) < 1e-13)
        let invalid = try r.logDensityOfCholeskyFactor(at: y)
        #expect(invalid == -.infinity)
        #expect(throws: ProbabilityError.self) { try LKJDistribution(dimension: 1, shape: 1) }
        #expect(throws: ProbabilityError.self) { try LKJDistribution(dimension: 2, shape: .nan) }
        #expect(throws: ProbabilityError.self) { try r.logDensity(at: [[1]]) }
    }

    @Test("固定種子矩陣抽樣可重現，成對共變異數符合解析值")
    func matrixSampling() throws {
        let laws: [any MatrixLaw] = try [
            WishartDistribution.wishart(degreesOfFreedom: 10.5, scale: scale),
            WishartDistribution.inverseWishart(degreesOfFreedom: 13, scale: scale),
            MatrixVariateDistribution.normal(mean: location, rowCovariance: scale, columnCovariance: columns),
            MatrixVariateDistribution.studentT(degreesOfFreedom: 12, location: location,
                                                rowScale: scale, columnScale: columns),
            MatrixBetaDistribution.typeI(dimension: 2, alpha: 2, beta: 5),
            MatrixBetaDistribution.typeII(dimension: 2, alpha: 2, beta: 12),
            LKJDistribution(dimension: 4, shape: 1.3)
        ]
        for law in laws {
            var first = SimulationRNG(seed: 901), second = first
            let a = try law.sample(count: 3, using: &first)
            let b = try law.sample(count: 3, using: &second)
            let sum = try law.logLikelihood(a)
            #expect(a == b && sum.isFinite)
            let mean = try #require(law.mean)
            let variance = try #require(try law.covariance(between: (1,0), and: (1,0)))
            let cross = try #require(try law.covariance(between: (1,0), and: (0,0)))
            let variance0 = try #require(try law.covariance(between: (0,0), and: (0,0)))
            var total = 0.0, squares = 0.0, products = 0.0
            let n = 8000
            for _ in 0..<n {
                let s = try law.sample(using: &first)
                let e = s[1][0] - mean[1][0]
                total += e
                squares += e * e
                products += e * (s[0][0] - mean[0][0])
            }
            #expect(abs(total / Double(n)) < 6 * sqrt(variance / Double(n)))
            #expect(abs(squares / Double(n) - variance) < 0.15 * variance)
            #expect(abs(products / Double(n) - cross) <= 0.13 * sqrt(variance * variance0))
        }
    }
}
