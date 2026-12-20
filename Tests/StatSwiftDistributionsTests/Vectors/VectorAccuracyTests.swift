import Foundation
import StatSwiftDistributions
import Testing

@Suite("多元分配數值穩定性")
struct VectorAccuracyTests {
    @Test("大形狀矩陣貝他在中心的對數密度，對照 60 位精度")
    func matrixBetaAtMode() throws {
        let cases = [(1,1e12,13.936292795599394,12.549998434479503),
                     (2,1e10,35.24769669801514,31.08881361465547)]
        for (p,a,first,second) in cases {
            let b1 = try MatrixBetaDistribution.typeI(dimension: p,alpha: a,beta: a)
            let b2 = try MatrixBetaDistribution.typeII(dimension: p,alpha: a,beta: a)
            let identity = p == 1 ? [[1.0]] : [[1,0],[0,1]]
            let lp1 = try b1.logDensity(at: identity.map { row in row.map { 0.5 * $0 } })
            let lp2 = try b2.logDensity(at: identity)
            #expect(abs(lp1 - first) < 1e-10)
            #expect(abs(lp2 - second) < 1e-10)
            if p == 2 {
                let near1 = try b1.logDensity(at: [[0.5,1e-6],[1e-6,0.5]])
                let near2 = try b2.logDensity(at: [[1,2e-6],[2e-6,1]])
                #expect(abs(near1 - 35.16769669802699) < 1e-10)
                #expect(abs(near2 - 31.0688136146614) < 1e-10)
            }
        }
    }

    @Test("中高維 von Mises–Fisher 級數縮放與漸近展開")
    func largeDimension() throws {
        let cases: [(Int,Double,Double,Double)] = [
            (2,1e-8,-1.8378770564093454,0.5),
            (40,200,68.38204066071323,0.0004422717284034931),
            (65,700,151.53146288944882,6.24107230629879e-05),
            (21,1800,56.60165566508831,3.0709749948568073e-06)
        ]
        for (d,k,peak,variance) in cases {
            let mu = [1.0] + [Double](repeating: 0, count: d-1)
            let law = try VonMisesFisherDistribution(meanDirection: mu,concentration: k)
            let value = try law.logDensity(at: mu)
            #expect(abs(value - peak) < 1e-11 && abs(law.covariance[0][0] - variance) < 1e-13)
        }
    }

    @Test("計數表與係數遞推拒絕超出上限的輸入，極端勝算仍可計算")
    func boundedTables() throws {
        let law = try FisherMultivariateHypergeometricDistribution(population: [2,2],draws: 2,odds: [1e-300,1e300])
        let rare = try law.logProbability(of: [2,0]), certain = try law.probability(of: [0,2])
        #expect(abs(rare + 1200 * log(10.0)) < 1e-11 && certain == 1)
        #expect(throws: ProbabilityError.self) {
            try FisherMultivariateHypergeometricDistribution(population: [5000,5000],draws: 5000,odds: [1,2])
        }
        let row = [Double](repeating: 0.05,count: 20)
        let p = try PoissonMultinomialDistribution(probabilities: [[Double]](repeating: row,count: 40))
        #expect(throws: ProbabilityError.self) { try p.logProbability(of: [Int](repeating: 2,count: 20)) }
        let zero = try MultivariatePoissonDistribution(rates: [0,0,0],sharedRate: 0)
        let origin = try zero.probability(of: [0,0,0])
        #expect(origin == 1)
    }

    @Test("極小類別比例與高維相依結構保留對數精度")
    func rareFractions() throws {
        let law = try GeneralizedDirichletDistribution(alpha: [1,1],beta: [2,1])
        let value = try law.logDensity(at: [1,1e-80,1e-100])
        #expect(abs(value - log(2.0)) < 2e-13)
        let n = try NegativeMultinomialDistribution(successes: 4,successProbability: 1,
                                                     failureProbabilities: [1e-200,1e-150])
        let rare = try n.logProbability(of: [2,0])
        #expect(abs(rare - log(10.0) - 2 * log(1e-200)) < 1e-12)
        let c = try ArchimedeanCopula.gumbel(dimension: 20,theta: 5)
        let lp = try c.logDensity(at: [Double](repeating: 1e-200,count: 20))
        #expect(lp.isFinite)
    }
}
