import Foundation

extension PlackettLuceDistribution {
    /// 已知候選集合時，依序選出的前 k 名。未列出的物件可以任意排序。
    /// candidates 為 nil 時使用全體候選者。索引皆是原權重陣列的索引。
    public func logProbability(ofPrefix prefix: [Int], among candidates: [Int]? = nil) throws -> Double {
        let available = candidates ?? Array(weights.indices)
        var rest = Set(available)
        guard !available.isEmpty, available.count == rest.count,
              available.allSatisfy({ weights.indices.contains($0) }) else {
            throw ProbabilityError.invalidParameter("候選者須為非空、不重複的有效編號集合")
        }
        for item in prefix {
            guard rest.remove(item) != nil else { return -.infinity }
        }
        // 由後往前加入候選者，避免從總權重反覆相減。以固定順序加總，與集合列舉順序無關。
        var remaining = -Double.infinity
        for item in rest.sorted() {
            remaining = ProbabilityMath.logAdd(remaining, log(weights[item]))
        }
        var result = CompensatedSum()
        for item in prefix.reversed() {
            let w = log(weights[item])
            result.add(-ProbabilityMath.softplus(remaining - w))
            remaining = ProbabilityMath.logAdd(remaining, w)
        }
        return result.value
    }

    public func probability(ofPrefix prefix: [Int], among candidates: [Int]? = nil) throws -> Double {
        exp(try logProbability(ofPrefix: prefix, among: candidates))
    }

    /// Bradley–Terry 成對勝負。亦為完整排名中 winner 領先 loser 的邊際機率之對數。
    public func logProbability(ofWinner winner: Int, over loser: Int) throws -> Double {
        guard winner != loser, weights.indices.contains(winner), weights.indices.contains(loser) else {
            throw ProbabilityError.invalidParameter("成對比較須有兩位不同且有效的候選者")
        }
        return -ProbabilityMath.softplus(log(weights[loser]) - log(weights[winner]))
    }

    public func probability(ofWinner winner: Int, over loser: Int) throws -> Double {
        exp(try logProbability(ofWinner: winner, over: loser))
    }
}
