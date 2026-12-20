import Foundation

/// 獨立性虛無假設下，固定列總數與欄總數的隨機列聯表。
public struct ContingencyTableDistribution: Sendable {
    public let rowTotals: [Int]
    public let columnTotals: [Int]
    public let total: Int

    public init(rowTotals: [Int], columnTotals: [Int]) throws {
        let n = try VectorCountMath.total(rowTotals)
        guard try VectorCountMath.total(columnTotals) == n else {
            throw ProbabilityError.invalidParameter("列總數與欄總數不符")
        }
        guard rowTotals.count <= 16_777_216 / columnTotals.count else {
            throw ProbabilityError.numerical("列聯表大小")
        }
        self.rowTotals = rowTotals
        self.columnTotals = columnTotals
        total = n
    }

    public var mean: [[Double]] {
        rowTotals.map { n in columnTotals.map { Double(n) * (Double($0) / Double(total)) } }
    }

    public func covariance(between first: (Int,Int), and second: (Int,Int)) throws -> Double {
        try VectorMath.check(first,second,rows: rowTotals.count,columns: columnTotals.count)
        if total == 1 { return 0 }
        let (i,j) = first, (k,l) = second
        let rowFactor = Double(i == k ? total - rowTotals[k] : -rowTotals[k]) / Double(total)
        let colFactor = Double(j == l ? total - columnTotals[l] : -columnTotals[l]) / Double(total)
        return Double(rowTotals[i]) * rowFactor * Double(columnTotals[j]) * colFactor / Double(total - 1)
    }

    public func logProbability(of table: [[Int]]) throws -> Double {
        guard table.count == rowTotals.count, table.allSatisfy({ $0.count == columnTotals.count }) else {
            throw ProbabilityError.invalidObservation("列聯表維度")
        }
        var left = columnTotals, sum = CompensatedSum()
        for i in table.indices {
            guard VectorCountMath.hasTotal(table[i],rowTotals[i]) else { return -.infinity }
            if rowTotals[i] == 0 { continue }
            let law = try MultivariateHypergeometricDistribution(population: left, draws: rowTotals[i])
            let term = try law.logProbability(of: table[i])
            if term == -.infinity { return -.infinity }
            sum.add(term)
            for j in left.indices { left[j] -= table[i][j] }
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func probability(of table: [[Int]]) throws -> Double { exp(try logProbability(of: table)) }

    public func sample(using rng: inout SimulationRNG) throws -> [[Int]] {
        var left = columnTotals
        var result = [[Int]](repeating: [Int](repeating: 0, count: left.count), count: rowTotals.count)
        for i in result.indices where rowTotals[i] > 0 {
            let law = try MultivariateHypergeometricDistribution(population: left, draws: rowTotals[i])
            result[i] = try law.sample(using: &rng)
            for j in left.indices { left[j] -= result[i][j] }
        }
        return result
    }

    public func sample(count: Int, using rng: inout SimulationRNG) throws -> [[[Int]]] {
        try ProbabilityMath.draws(count) { try self.sample(using: &rng) }
    }

    public func logLikelihood(_ observations: some Sequence<[[Int]]>) throws -> Double {
        try ProbabilityMath.likelihood(observations, logValue: logProbability(of:))
    }
}
