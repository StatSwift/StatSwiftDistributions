import Foundation

/// 保留同秩樣式的條件虛無分配。表內以兩倍統計量為整數座標。
public struct ConditionalRankDistribution: Sendable {
    public enum ZeroRule: Sendable {
        /// 排秩前移除零差。
        case drop
        /// 零差參與排秩，不參與正負號置換。
        case pratt
    }

    public let doubledStatistic: Int
    public let doubledDistribution: DiscreteMassTable
    public var statistic: Double { Double(doubledStatistic) / 2 }
    /// 兩端都包含觀測點。
    public let logLowerInclusive: Double
    public let logUpperInclusive: Double
    /// 雙尾慣例為較小單尾的兩倍，最大為 1。
    public var doubledMinimumPValue: Double {
        min(1, 2 * exp(min(logLowerInclusive, logUpperInclusive)))
    }

    private init(observed: Int, logWeights: [Double], first: Int = 0) throws {
        doubledStatistic = observed
        let law = try DiscreteMassTable(first: first, logWeights: logWeights)
        doubledDistribution = law
        logLowerInclusive = try law.tails(at: observed).logLower
        logUpperInclusive = try law.tails(at: observed - 1).logUpper
    }

    // 零起算的 [i, j) 對應一開始算的秩 i+1 到 j，平均秩乘二為 i+1+j。
    private static func doubledRanks(_ x: [Double]) throws -> [Int] {
        guard x.allSatisfy({ $0.isFinite }) else {
            throw ProbabilityError.invalidObservation("秩資料須為有限值")
        }
        let order = x.indices.sorted { x[$0] < x[$1] }
        var ranks = [Int](repeating: 0, count: x.count)
        var i = 0
        while i < x.count {
            var j = i + 1
            while j < x.count && x[order[j]] == x[order[i]] { j += 1 }
            for p in i..<j { ranks[order[p]] = i + 1 + j }
            i = j
        }
        return ranks
    }

    /// 給定合併分數且組別可交換。U 計第一組勝場，每次平手計半分。
    public static func mannWhitney(first: [Double], second: [Double]) throws -> Self {
        guard !first.isEmpty, !second.isEmpty,
              first.count <= DiscreteMath.maxTerms, second.count <= DiscreteMath.maxTerms else {
            throw ProbabilityError.invalidParameter("Mann–Whitney 需要兩組非空樣本且樣本數不得超限")
        }
        let n = first.count + second.count
        try DiscreteMassTable.checkSize(n)
        let ranks = try doubledRanks(first + second)
        let observed = ranks.prefix(first.count).reduce(0, +) - first.count * (first.count + 1)
        if ranks.allSatisfy({ $0 == n + 1 }) {
            return try Self(observed: observed, logWeights: [0], first: observed)
        }
        // 選較小組，若選第二組則用 U₁ + U₂ = n₁n₂ 還原方向。
        let k = min(first.count, second.count)
        let maxU = 2 * first.count * second.count
        let offset = k * (k + 1)
        let width = offset + maxU + 1
        try DiscreteMassTable.checkSize(width, work: Double(width) * Double(k) * Double(n))
        var dp = [Double](repeating: -.infinity, count: (k + 1) * width)
        dp[0] = 0
        for (i, rank) in ranks.enumerated() {
            // 倒序更新，每筆資料只可選取一次。同分的不同個案仍分開計數。
            for j in (1...min(i + 1, k)).reversed() {
                let base = (j - 1) * width
                for s in 0..<(width - rank) where dp[base + s] != -.infinity {
                    let dest = base + width + s + rank
                    dp[dest] = ProbabilityMath.logAdd(dp[dest], dp[base + s])
                }
            }
        }
        var logs = Array(dp[(k * width + offset)...])
        if first.count > second.count { logs.reverse() }
        return try Self(observed: observed, logWeights: logs)
    }

    /// 給定絕對差後，每筆非零差的正負號獨立且等機率。回傳正秩和 W⁺。
    public static func wilcoxonSignedRank(differences: [Double], zeroRule: ZeroRule = .drop) throws -> Self {
        try DiscreteMassTable.checkSize(differences.count)
        let x: [Double]
        switch zeroRule {
        case .drop: x = differences.filter { $0 != 0 }
        case .pratt: x = differences
        }
        let ranks = try doubledRanks(x.map { abs($0) })
        let active = x.indices.filter { x[$0] != 0 }
        let total = active.reduce(0) { $0 + ranks[$1] }
        let observed = active.reduce(0) { $0 + (x[$1] > 0 ? ranks[$1] : 0) }
        try DiscreteMassTable.checkSize(total + 1, work: Double(total + 1) * Double(active.count))
        var logs = [Double](repeating: -.infinity, count: total + 1)
        logs[0] = 0
        var high = 0
        for i in active {
            let r = ranks[i]
            for s in (0...high).reversed() where logs[s] != -.infinity {
                logs[s + r] = ProbabilityMath.logAdd(logs[s + r], logs[s])
            }
            high += r
        }
        return try Self(observed: observed, logWeights: logs)
    }
}
