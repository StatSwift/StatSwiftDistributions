import Foundation
import StatSwiftDistributions
import Testing

@Suite("二元向量、排列與固定邊際列聯表")
struct CombinatorialTests {
    private func checkBinary(_ law: any IntegerVectorLaw, mean: [Double],
                             covariance: [[Double]], expected: Double) throws {
        let lp = try law.logProbability(of: [1,0,1])
        #expect(abs(lp - expected) < 1e-13)
        var m = [0.0,0,0], c = [[Double]](repeating: m, count: 3), total = 0.0
        for mask in 0..<8 {
            let x = (0..<3).map { (mask >> $0) & 1 }
            let p = try law.probability(of: x)
            total += p
            for i in x.indices {
                m[i] += p * Double(x[i])
                for j in x.indices {
                    c[i][j] += p * (Double(x[i]) - mean[i]) * (Double(x[j]) - mean[j])
                }
            }
        }
        #expect(abs(total - 1) < 1e-13)
        var first = SimulationRNG(seed: 129), second = first
        let sample = try law.sample(count: 8_000, using: &first)
        let again = try law.sample(count: 8_000, using: &second)
        #expect(sample == again)
        for i in m.indices {
            let observed = Double(sample.reduce(0) { $0 + $1[i] }) / 8_000
            #expect(abs(m[i] - mean[i]) < 1e-13 && abs(observed - mean[i]) < 0.03)
            for j in m.indices {
                let joint = Double(sample.reduce(0) { $0 + $1[i] * $1[j] }) / 8_000
                #expect(abs(c[i][j] - covariance[i][j]) < 1e-13)
                #expect(abs(joint - mean[i] * mean[j] - c[i][j]) < 0.03)
            }
        }
        let outside = try law.probability(of: [1,2,0])
        #expect(outside == 0)
        #expect(throws: ProbabilityError.self) { try law.probability(of: [0,1]) }
    }

    @Test("Ising 二元編碼的配分函數和動差")
    func ising() throws {
        let j = [[0,0.3,-0.2],[0.3,0,0.4],[-0.2,0.4,0]]
        let law = try BinaryIsingDistribution(fields: [-0.3,0.6,0.8], interactions: j)
        try checkBinary(law,mean: law.mean,covariance: law.covariance,expected: -2.6938873450364706)
        let rare = try BinaryIsingDistribution(fields: [-1000], interactions: [[0]])
        let tail = try rare.logProbability(of: [1])
        #expect(tail == -1000)
        #expect(throws: ProbabilityError.self) {
            try BinaryIsingDistribution(fields: [0,1], interactions: [[0,1],[2,0]])
        }
    }

    @Test("有限行列式點過程可傳入 L 矩陣或低秩特徵")
    func determinantal() throws {
        let l = [[2,0.3,-0.2],[0.3,1,0.4],[-0.2,0.4,1.5]]
        let law = try DeterminantalPointProcessDistribution(lKernel: l)
        try checkBinary(law,mean: law.mean,covariance: law.covariance,expected: -1.5657260480612452)
        let single = try DeterminantalPointProcessDistribution(features: [[1],[2],[0]])
        let p = try single.probability(of: [0,1,0]), empty = try single.probability(of: [0,0,0])
        let pair = try single.probability(of: [1,1,0])
        #expect(abs(p - 4.0/6) < 1e-13 && abs(empty - 1.0/6) < 1e-13 && pair == 0)
        var rng = SimulationRNG(seed: 177)
        let draws = try single.sample(count: 1_000, using: &rng)
        #expect(draws.allSatisfy { $0[2] == 0 && $0[0] + $0[1] <= 1 })
        #expect(throws: ProbabilityError.self) { try DeterminantalPointProcessDistribution(lKernel: [[1,2],[2,1]]) }
        #expect(throws: ProbabilityError.self) { try DeterminantalPointProcessDistribution(features: [[]]) }
    }

    private func permutations(_ values: [Int]) -> [[Int]] {
        if values.isEmpty { return [[]] }
        return values.flatMap { i in permutations(values.filter { $0 != i }).map { [i] + $0 } }
    }

    @Test("完整列舉 Plackett–Luce 排名與 Mallows 逆序對數目")
    func rankings() throws {
        let m = try MallowsDistribution(center: [2,0,1,3], dispersion: 1.25)
        let p = try PlackettLuceDistribution(weights: [1,2,3,4])
        let x = [1,2,3,0]
        let lm = try m.logProbability(of: x), lp = try p.logProbability(of: x)
        #expect(abs(lm + 4.646528760320553) < 1e-13)
        #expect(abs(lp + 2.813410716760036) < 1e-13)
        var massM = 0.0, massP = 0.0, distance = 0.0, variance = 0.0, rank = 0.0, rankVariance = 0.0
        let item = try p.rankMoments(of: 1), mean = try #require(item.mean), expectedVar = try #require(item.variance)
        for y in permutations(x) {
            let a = try m.probability(of: y), b = try p.probability(of: y)
            massM += a
            massP += b
            let d = Double(try m.inversionDistance(of: y))
            let r = Double(try #require(y.firstIndex(of: 1))) + 1
            distance += a * d
            variance += a * (d - m.expectedDistance) * (d - m.expectedDistance)
            rank += b * r
            rankVariance += b * (r - mean) * (r - mean)
        }
        #expect(abs(massM - 1) < 1e-13 && abs(massP - 1) < 1e-13)
        #expect(abs(distance - m.expectedDistance) < 1e-13 && abs(variance - m.distanceVariance) < 1e-13)
        #expect(abs(rank - mean) < 1e-13 && abs(rankVariance - expectedVar) < 1e-13)
        for law in [p,m] as [any IntegerVectorLaw] {
            var a = SimulationRNG(seed: 847), b = a
            let sample = try law.sample(count: 8_000, using: &a), again = try law.sample(count: 8_000, using: &b)
            let first = sample.filter { $0[0] == 2 }.count
            var probability = 0.0
            for y in permutations(x) where y[0] == 2 { probability += try law.probability(of: y) }
            #expect(sample == again && abs(Double(first) / 8_000 - probability) < 0.025)
            let duplicate = try law.probability(of: [1,1,2,3])
            #expect(duplicate == 0)
            #expect(throws: ProbabilityError.self) { try law.logProbability(of: [1,2]) }
        }
        let uniform = try MallowsDistribution(center: x, dispersion: 0)
        let flat = try uniform.probability(of: x)
        #expect(abs(flat - 1.0/24) < 1e-14)
        #expect(throws: ProbabilityError.self) { try MallowsDistribution(center: [1,1], dispersion: 0) }
        #expect(throws: ProbabilityError.self) { try PlackettLuceDistribution(weights: [0,1]) }
    }

    @Test("固定列欄總數的隨機列聯表與 SciPy random_table 一致")
    func fixedMargins() throws {
        let law = try ContingencyTableDistribution(rowTotals: [4,4,6], columnTotals: [5,4,5])
        let table = [[1,2,1],[3,0,1],[1,2,3]]
        let lp = try law.logProbability(of: table)
        #expect(abs(lp + 4.472638293696652) < 1e-13)
        let wrong = try law.probability(of: [[0,2,2],[3,0,1],[1,2,3]])
        #expect(wrong == 0)
        var a = SimulationRNG(seed: 19), b = a
        let sample = try law.sample(count: 4_000, using: &a), again = try law.sample(count: 4_000, using: &b)
        let ll = try law.logLikelihood(sample)
        #expect(sample == again && ll.isFinite)
        let m = law.mean
        let empirical = sample.reduce(0.0) { $0 + (Double($1[1][0]) - m[1][0]) * (Double($1[2][2]) - m[2][2]) }
        let target = try law.covariance(between: (1,0), and: (2,2))
        #expect(abs(empirical / 4_000 - target) < 0.04)
        let zeroRow = try ContingencyTableDistribution(rowTotals: [1,0], columnTotals: [0,1])
        let point = try zeroRow.probability(of: [[0,1],[0,0]])
        #expect(point == 1)
        #expect(throws: ProbabilityError.self) { try law.logProbability(of: [[1,2]]) }
        #expect(throws: ProbabilityError.self) {
            try ContingencyTableDistribution(rowTotals: [1,2], columnTotals: [2,3])
        }
    }
}
