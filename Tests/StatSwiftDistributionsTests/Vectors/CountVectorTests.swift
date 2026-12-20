import Foundation
import StatSwiftDistributions
import Testing

@Suite("多類別計數的聯合分配")
struct CountVectorTests {
    let counts = [1,2,3]
    let population = [5,12,7]
    let shapes = [0.8,1.3,2.4]
    let rows = [[0.2,0.3,0.5],[0,0.6,0.4],[0.1,0.8,0.1],
                [0.2,0.2,0.6],[0.4,0.1,0.5],[0.1,0.4,0.5]]

    private func checkFinite(_ law: any IntegerVectorLaw, expected: Double,
                             mean: [Double], covariance: [[Double]]) throws {
        let observed = try law.logProbability(of: counts)
        #expect(abs(observed - expected) < 2e-13)
        let impossible = try law.probability(of: [1,2,4])
        let invalid = try law.probability(of: [-1,3,4])
        let huge = try law.probability(of: [1,2,Int.max])
        #expect(impossible == 0 && invalid == 0 && huge == 0)
        #expect(throws: ProbabilityError.self) { try law.probability(of: [1,5]) }
        var mass = 0.0, m = [0.0,0,0], c = [[Double]](repeating: [0,0,0], count: 3)
        for i in 0...6 {
            for j in 0...(6-i) {
                let x = [i,j,6-i-j]
                let p = try law.probability(of: x)
                mass += p
                for u in x.indices {
                    m[u] += p * Double(x[u])
                    for v in x.indices {
                        c[u][v] += p * (Double(x[u]) - mean[u]) * (Double(x[v]) - mean[v])
                    }
                }
            }
        }
        #expect(abs(mass - 1) < 2e-13)
        for u in m.indices {
            #expect(abs(m[u] - mean[u]) < 2e-13)
            for v in m.indices { #expect(abs(c[u][v] - covariance[u][v]) < 2e-13) }
        }
        try checkSample(law, mean: mean, covariance: covariance)
    }

    private func checkSample(_ law: any IntegerVectorLaw, mean: [Double], covariance: [[Double]]) throws {
        var first = SimulationRNG(seed: 375), second = first
        let s = try law.sample(count: 5, using: &first)
        let again = try law.sample(count: 5, using: &second)
        let ll = try law.logLikelihood(s)
        #expect(s == again && ll.isFinite)
        var totals = [Double](repeating: 0, count: mean.count)
        var squares = 0.0, product = 0.0
        let n = 9000
        for _ in 0..<n {
            let y = try law.sample(using: &first)
            for i in y.indices { totals[i] += Double(y[i]) }
            let a = Double(y[0]) - mean[0]
            squares += a * a
            product += a * (Double(y[1]) - mean[1])
        }
        for i in mean.indices {
            let error = abs(totals[i] / Double(n) - mean[i])
            #expect(error < 6 * sqrt(covariance[i][i] / Double(n)) + 1e-10)
        }
        #expect(abs(squares / Double(n) - covariance[0][0]) < 0.15 * covariance[0][0])
        let limit = 0.12 * sqrt(covariance[0][0] * covariance[1][1])
        #expect(abs(product / Double(n) - covariance[0][1]) < limit)
    }

    @Test("Dirichlet–多項和廣義版本對照 SciPy 與完整列舉")
    func dirichletMultinomial() throws {
        let d = try DirichletMultinomialDistribution(trials: 6, concentrations: shapes)
        let g = try GeneralizedDirichletMultinomialDistribution(trials: 6, alpha: [0.8,1.3], beta: [4.1,8.5])
        try checkFinite(d, expected: -2.939565540350603, mean: d.mean, covariance: d.covariance)
        try checkFinite(g, expected: -3.535616827427935, mean: g.mean, covariance: g.covariance)
        let point = try DirichletMultinomialDistribution(trials: 0, concentrations: shapes)
        let lp = try point.logProbability(of: [0,0,0])
        #expect(lp == 0)
        let diffuse = try DirichletMultinomialDistribution(trials: 1_000_000, concentrations: [1,1])
        let center = try diffuse.logProbability(of: [500_000,500_000])
        #expect(abs(center + log(1_000_001.0)) < 2e-11)
        #expect(throws: ProbabilityError.self) {
            try DirichletMultinomialDistribution(trials: -1, concentrations: shapes)
        }
        #expect(throws: ProbabilityError.self) {
            try GeneralizedDirichletMultinomialDistribution(trials: 3, alpha: [2], beta: [0])
        }
    }

    @Test("多元超幾何、Fisher 非中央超幾何及補集對稱")
    func finitePopulation() throws {
        let h = try MultivariateHypergeometricDistribution(population: population, draws: 6)
        let f = try FisherMultivariateHypergeometricDistribution(population: population, draws: 6, odds: [0.5,1,3])
        try checkFinite(h, expected: -2.455592262119225, mean: h.mean, covariance: h.covariance)
        try checkFinite(f, expected: -1.9011553323891353, mean: f.mean, covariance: f.covariance)
        let inverse = try FisherMultivariateHypergeometricDistribution(
            population: population, draws: 18, odds: [2,1,1.0/3])
        let delta = try inverse.logProbability(of: [4,10,4]) - f.logProbability(of: counts)
        #expect(abs(delta) < 1e-13)
        let same = try FisherMultivariateHypergeometricDistribution(population: population, draws: 6, odds: [4,4,4])
        let equal = try same.logProbability(of: counts) - h.logProbability(of: counts)
        #expect(abs(equal) < 1e-13)
        let point = try MultivariateHypergeometricDistribution(population: [0,1,0], draws: 1)
        var rng = SimulationRNG(seed: 1)
        let y = try point.sample(using: &rng)
        #expect(y == [0,1,0] && point.covariance[1][1] == 0)
        #expect(throws: ProbabilityError.self) {
            try MultivariateHypergeometricDistribution(population: [Int.max,1], draws: 0)
        }
        #expect(throws: ProbabilityError.self) {
            try FisherMultivariateHypergeometricDistribution(population: population, draws: 2, odds: [0,1,1])
        }
    }

    @Test("卜瓦松多項的係數計算保留微小機率")
    func poissonMultinomial() throws {
        let p = try PoissonMultinomialDistribution(probabilities: rows)
        try checkFinite(p, expected: -1.8629375837632094, mean: p.mean, covariance: p.covariance)
        let rare = try PoissonMultinomialDistribution(probabilities: [[1,1e-210],[1,1e-210]])
        let tail = try rare.logProbability(of: [0,2])
        #expect(abs(tail - 2 * log(1e-210)) < 1e-12)
        let zero = try PoissonMultinomialDistribution(probabilities: [[1,0],[0,1]])
        let impossible = try zero.logProbability(of: [0,2])
        #expect(impossible == -.infinity)
        #expect(throws: ProbabilityError.self) { try PoissonMultinomialDistribution(probabilities: [[1],[1,0]]) }
        #expect(throws: ProbabilityError.self) { try PoissonMultinomialDistribution(probabilities: [[0.1,0.8]]) }
    }

    @Test("達到目標前累積的計數，對照負二項、Dirichlet 混合與無放回抽樣")
    func stoppingCounts() throws {
        let n = try NegativeMultinomialDistribution(successes: 3.2, successProbability: 0.3,
                                                    failureProbabilities: [0.3,0.25,0.15])
        let d = try DirichletNegativeMultinomialDistribution(successes: 3.2, successConcentration: 4.5,
                                                             failureConcentrations: shapes)
        let h = try MultivariateNegativeHypergeometricDistribution(marked: 7, unmarked: population, stopAfter: 4)
        let ln = try n.logProbability(of: counts), ld = try d.logProbability(of: counts)
        let lh = try h.logProbability(of: counts)
        #expect(abs(ln + 5.855882671828711) < 2e-13)
        #expect(abs(ld + 5.883541025277474) < 2e-13)
        #expect(abs(lh + 5.614174036197689) < 2e-13)
        try checkSample(n, mean: n.mean, covariance: n.covariance)
        try checkSample(h, mean: h.mean, covariance: h.covariance)
        let stable = try DirichletNegativeMultinomialDistribution(successes: 8, successConcentration: 10,
                                                                  failureConcentrations: shapes)
        try checkSample(stable, mean: #require(stable.mean), covariance: #require(stable.covariance))
        let heavy = try DirichletNegativeMultinomialDistribution(successes: 1, successConcentration: 1,
                                                                 failureConcentrations: shapes)
        #expect(heavy.mean == nil && heavy.covariance == nil)
        let zero = try NegativeMultinomialDistribution(successes: 2, successProbability: 1, failureProbabilities: [0,0])
        let p = try zero.probability(of: [0,0]), q = try zero.probability(of: [1,0])
        #expect(p == 1 && q == 0)
        for law in [n,d,h] as [any IntegerVectorLaw] {
            let invalid = try law.probability(of: [-1,0,0])
            #expect(invalid == 0)
            #expect(throws: ProbabilityError.self) { try law.logProbability(of: [1]) }
        }
        #expect(throws: ProbabilityError.self) {
            try NegativeMultinomialDistribution(successes: 2, successProbability: 0, failureProbabilities: [1])
        }
        #expect(throws: ProbabilityError.self) {
            try DirichletNegativeMultinomialDistribution(successes: 0, successConcentration: 1, failureConcentrations: [1])
        }
        #expect(throws: ProbabilityError.self) {
            try MultivariateNegativeHypergeometricDistribution(marked: 2, unmarked: population, stopAfter: 3)
        }
    }

    @Test("多元卜瓦松的共用次數，含零速率與大參數")
    func commonPoisson() throws {
        let p = try MultivariatePoissonDistribution(rates: shapes, sharedRate: 1.3)
        let lp = try p.logProbability(of: counts)
        #expect(abs(lp + 3.939849440318884) < 1e-13)
        try checkSample(p, mean: p.mean, covariance: p.covariance)
        let same = try MultivariatePoissonDistribution(rates: [0,0], sharedRate: 2)
        let point = try same.probability(of: [2,2]), off = try same.probability(of: [1,2])
        #expect(abs(point - 2 * exp(-2.0)) < 1e-14 && off == 0)
        let large = try MultivariatePoissonDistribution(rates: [1e4,2e4], sharedRate: 3e4)
        let center = try large.logProbability(of: [40_000,50_000])
        #expect(center.isFinite && center < 0)
        #expect(throws: ProbabilityError.self) { try p.logProbability(of: [2]) }
        #expect(throws: ProbabilityError.self) { try MultivariatePoissonDistribution(rates: [-1,1], sharedRate: 1) }
    }

    @Test("Ewens 以相同群大小的群數為座標")
    func ewens() throws {
        let law = try EwensDistribution(sampleSize: 6, theta: 1.4)
        let lp = try law.logProbability(of: [1,1,1,0,0,0])
        #expect(abs(lp + 1.6631094378116156) < 1e-13)
        let impossible = try law.probability(of: [6,0,1,0,0,0])
        #expect(impossible == 0)
        let flat = try EwensDistribution(sampleSize: 6, theta: 1)
        let pair = try flat.covariance(betweenSizes: 1, and: 2)
        let large = try flat.covariance(betweenSizes: 5, and: 6)
        #expect(abs(flat.mean[2] - 1.0/3) < 1e-14 && abs(pair) < 1e-14)
        #expect(abs(large + 1.0/30) < 1e-14)
        var a = SimulationRNG(seed: 75), b = a
        let draws = try law.sample(count: 5_000, using: &a)
        let again = try law.sample(count: 5_000, using: &b)
        #expect(draws == again)
        #expect(draws.allSatisfy { x in x.indices.map { ($0+1) * x[$0] }.reduce(0,+) == 6 })
        #expect(abs(Double(draws.map { $0[0] }.reduce(0,+)) / 5_000 - law.mean[0]) < 0.06)
        #expect(throws: ProbabilityError.self) { try law.covariance(betweenSizes: 0, and: 2) }
        #expect(throws: ProbabilityError.self) { try EwensDistribution(sampleSize: 1, theta: 0) }
    }
}
