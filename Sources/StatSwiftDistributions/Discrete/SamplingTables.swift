import Foundation

extension DiscreteMassTable {
    /// 每次計數至多增加一。以當前計數和已抽取數決定成功與失敗的對數勝算。
    private static func increasingCount(
        steps: Int, capacity: Int, misses: Int, offset: Int = 0,
        logOdds: (Int, Int) -> Double
    ) throws -> Self {
        let width = min(capacity, misses, steps) + 1
        try checkSize(width, work: Double(steps) * Double(width))
        var row = [0.0], low = 0
        for i in 0..<steps {
            if i & 255 == 0 { try Task.checkCancellation() }
            let nextLow = max(0, i + 1 - misses), high = min(i + 1, capacity)
            var next = [Double](repeating: -.infinity, count: high - nextLow + 1)
            for j in row.indices where row[j] > -.infinity {
                let k = j + low, odds = logOdds(i, k)
                if k >= nextLow {
                    let q = row[j] - ProbabilityMath.softplus(odds)
                    next[k - nextLow] = ProbabilityMath.logAdd(next[k - nextLow], q)
                }
                if k < high {
                    let p = row[j] - ProbabilityMath.softplus(-odds)
                    next[k + 1 - nextLow] = ProbabilityMath.logAdd(next[k + 1 - nextLow], p)
                }
            }
            row = next
            low = nextLow
        }
        return try .init(first: low + offset, logWeights: row)
    }

    /// 獨立伯努利試驗的成功數，各次成功率可以不同。
    public static func poissonBinomial(probabilities: [Double]) throws -> Self {
        guard probabilities.allSatisfy({ (0...1).contains($0) }) else {
            throw ProbabilityError.invalidParameter("卜瓦松二項成功率")
        }
        let sure = probabilities.lazy.filter { $0 == 1 }.count
        let odds = probabilities.filter { $0 > 0 && $0 < 1 }.map { log($0) - log1p(-$0) }
        return try increasingCount(steps: odds.count, capacity: odds.count, misses: odds.count, offset: sure) {
            i, _ in odds[i]
        }
    }

    /// Ewens 抽樣公式中的相異類別數。第 i+1 次出現新類別的機率為 θ/(θ+i)。
    public static func ewens(sampleSize: Int, concentration: Double) throws -> Self {
        try ProbabilityMath.positive(concentration)
        guard (0...DiscreteMath.limit).contains(sampleSize) else {
            throw ProbabilityError.invalidParameter("Ewens 樣本數")
        }
        return try increasingCount(steps: sampleSize, capacity: sampleSize, misses: sampleSize) {
            i, _ in log(concentration) - log(Double(i))
        }
    }

    /// 有放回、每類等機率，計算樣本中相異的類別數。
    public static func occupiedCategories(categories: Int, draws: Int) throws -> Self {
        guard (1...DiscreteMath.limit).contains(categories), (0...DiscreteMath.limit).contains(draws) else {
            throw ProbabilityError.invalidParameter("類別或抽取數")
        }
        return try increasingCount(steps: draws, capacity: categories, misses: draws) {
            _, k in log(Double(categories - k)) - log(Double(k))
        }
    }

    /// 生日問題中首次重複的抽取次數，計入最後一次。
    public static func firstRepeat(categories: Int) throws -> Self {
        try checkSize(categories)
        var survival = CompensatedSum(), logWeights = [Double]()
        for i in 1...categories {
            let p = Double(i) / Double(categories)
            logWeights.append(survival.value + log(p))
            if i < categories { survival.add(log1p(-p)) }
        }
        return try .init(first: 2, logWeights: logWeights)
    }

    /// 從 1 到 maximum 獨立等機率抽樣 draws 次，由小到大第 rank 個值，包含重複值。
    public static func uniformOrderStatistic(maximum: Int, draws: Int, rank: Int) throws -> Self {
        try checkSize(maximum)
        guard (1...DiscreteMath.limit).contains(draws), (1...draws).contains(rank) else {
            throw ProbabilityError.invalidParameter("次序統計量的樣本數或順位")
        }
        var previous = ProbabilityTails.below, weights = [Double]()
        for i in 1...maximum {
            let j = Double(i), k = Double(maximum - i)
            let current = try ProbabilityMath.betaTails(
                Double(rank), Double(draws - rank + 1), logX: -log1p(k / j), logY: -log1p(j / k)
            )
            weights.append(try DiscreteMath.difference(previous, current))
            previous = current
        }
        return try .init(first: 1, logWeights: weights)
    }

    /// Fisher 非中央超幾何。一次抽出的樣本依標記數 k 乘上 odds^k 的相對權重。
    public static func fisherNoncentralHypergeometric(
        population n: Int, marked m: Int, draws d: Int, odds: Double
    ) throws -> Self {
        try ProbabilityMath.positive(odds)
        let hyper = CountDistribution.hypergeometric(population: n, marked: m, draws: d)
        let (low, _) = try hyper.bounds()
        let high = min(m, d)
        try checkSize(high - low + 1)
        var terms = [0.0], weight = CompensatedSum()
        for i in low..<high {
            weight.add(ProbabilityMath.logRatio(Double(m - i), Double(i + 1)))
            weight.add(ProbabilityMath.logRatio(Double(d - i), Double(n - m - d + i + 1)))
            weight.add(log(odds))
            terms.append(weight.value)
        }
        return try .init(first: low, logWeights: terms)
    }

    /// Wallenius 非中央超幾何。逐次不放回抽樣，每個剩餘標記物的相對權重為 odds。
    public static func walleniusNoncentralHypergeometric(
        population n: Int, marked m: Int, draws d: Int, odds: Double
    ) throws -> Self {
        try ProbabilityMath.positive(odds)
        let (low, high) = try CountDistribution.hypergeometric(population: n, marked: m, draws: d).bounds()
        if low == high { return try .init(first: low, logWeights: [0]) }
        return try increasingCount(steps: d, capacity: m, misses: n - m) { i, k in
            log(odds) + log(Double(m - k)) - log(Double(n - m - i + k))
        }
    }
}
