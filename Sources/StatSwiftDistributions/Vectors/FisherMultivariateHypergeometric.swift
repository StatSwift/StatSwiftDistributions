import Foundation

/// Fisher 多元非中央超幾何。固定計數總和後，權重與 ∏ C(mᵢ,xᵢ) wᵢˣⁱ 成正比。
public struct FisherMultivariateHypergeometricDistribution: IntegerVectorLaw {
    public let population: [Int]
    public let draws: Int
    public let odds: [Double]
    public let mean: [Double]
    public let covariance: [[Double]]
    private let complement: Bool
    private let table: Table

    public init(population m: [Int], draws n: Int, odds w: [Double]) throws {
        let total = try VectorCountMath.total(m)
        guard (0...total).contains(n), m.count == w.count, w.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("Fisher 非中央超幾何母體、抽樣數或勝算")
        }
        let k = min(n,total - n)
        guard m.count <= 1024, k < 4096 / m.count else {
            throw ProbabilityError.numerical("Fisher 非中央超幾何遞推表大小")
        }
        population = m
        draws = n
        odds = w
        complement = n > total - n
        table = Table(m, k, complement ? w.map { -log($0) } : w.map { log($0) })
        let moments = table.moments()
        mean = complement ? m.indices.map { Double(m[$0]) - moments.0[$0] } : moments.0
        covariance = moments.1
    }

    public func logProbability(of counts: [Int]) throws -> Double {
        try VectorCountMath.check(counts, dimension: population.count)
        guard VectorCountMath.hasTotal(counts,draws),
              counts.indices.allSatisfy({ counts[$0] <= population[$0] }) else { return -.infinity }
        var sum = CompensatedSum(-table.suffix[0][table.n])
        for i in counts.indices {
            let index = complement ? population[i] - counts[i] : counts[i]
            sum.add(table.weights[i][index])
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var remaining = table.n, x = [Int]()
        for i in population.indices {
            let logs = table.conditional(i,remaining)
            let k = try DiscreteSampler(logWeights: logs).sample(using: &rng)
            x.append(complement ? population[i] - k : k)
            remaining -= k
        }
        return x
    }

    /// suffix[i][r] 存放從第 i 類到最後一類合計 r 件時的對數權重和。
    private struct Table: Sendable {
        let n: Int
        let weights: [[Double]]
        let suffix: [[Double]]

        init(_ m: [Int], _ n: Int, _ logOdds: [Double]) {
            self.n = n
            let center = logOdds[0]
            var weights = [[Double]](repeating: [0], count: m.count)
            var suffix = [[Double]](repeating: [Double](repeating: -.infinity, count: n + 1), count: m.count + 1)
            suffix[m.count][0] = 0
            for i in m.indices.reversed() {
                var sum = CompensatedSum()
                for k in 0..<min(n,m[i]) {
                    sum.add(log(Double(m[i] - k) / Double(k+1)) + (logOdds[i] - center))
                    weights[i].append(sum.value)
                }
                for r in 0...n {
                    var value = -Double.infinity
                    for k in 0...min(r,weights[i].count - 1) {
                        value = ProbabilityMath.logAdd(value,weights[i][k] + suffix[i+1][r-k])
                    }
                    suffix[i][r] = value
                }
            }
            self.weights = weights
            self.suffix = suffix
        }

        func conditional(_ i: Int, _ r: Int) -> [Double] {
            (0...min(r,weights[i].count - 1)).map { k in weights[i][k] + suffix[i+1][r-k] }
        }

        /// 逐類傳遞剩餘數的機率，以及已抽各類計數乘上該機率的一階動差。
        func moments() -> ([Double],[[Double]]) {
            let d = weights.count, empty = [Double](repeating: 0, count: n + 1)
            var mean = [Double](repeating: 0, count: d), second = VectorMath.diagonal(d,0)
            var mass = empty, first = [[Double]](repeating: empty, count: d)
            mass[n] = 1
            for i in weights.indices {
                var next = empty, nextFirst = [[Double]](repeating: empty, count: d)
                for r in 0...n where mass[r] > 0 {
                    let terms = conditional(i,r).map { exp($0 - suffix[i][r]) }
                    let total = compensatedSum(terms)
                    for k in terms.indices where terms[k] > 0 {
                        let p = terms[k] / total
                        let joint = p * mass[r], contribution = joint * Double(k)
                        next[r-k] += joint
                        nextFirst[i][r-k] += contribution
                        mean[i] += contribution
                        second[i][i] += contribution * Double(k)
                        for j in 0..<i {
                            let partial = first[j][r] * p
                            nextFirst[j][r-k] += partial
                            second[i][j] += partial * Double(k)
                        }
                    }
                }
                mass = next
                first = nextFirst
            }
            for i in weights.indices {
                for j in 0...i {
                    let c = second[i][j].addingProduct(-mean[i],mean[j])
                    second[i][j] = i == j ? max(0,c) : c
                    second[j][i] = second[i][j]
                }
            }
            return (mean,second)
        }
    }
}
