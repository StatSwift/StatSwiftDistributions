import Foundation

/// 狀態 i 表示目前尾端與樣式前 i 個符號相符。失配時沿用最長的較短前綴。
struct BernoulliPattern {
    let next: [[Int]]
    let restart: Int

    init(_ values: [Bool]) {
        let n = values.count
        var prefix = [Int](repeating: 0, count: n), table = [[Int]]()
        func move(_ i: Int, _ value: Bool) -> Int {
            var j = i
            while j > 0 && values[j] != value { j = prefix[j - 1] }
            return values[j] == value ? j + 1 : 0
        }
        for i in 0..<n {
            if i > 0 { prefix[i] = move(prefix[i - 1], values[i]) }
            table.append([move(i, false), move(i, true)])
        }
        next = table
        restart = prefix[n - 1]
    }
}

extension DiscreteMassTable {
    /// 離散三角分配。從 lower−1 的零權重線性增至眾數的 1，再降至 upper+1 的 0。
    public static func triangular(lower: Int, mode: Int, upper: Int) throws -> Self {
        guard lower <= mode, mode <= upper, UInt(bitPattern: upper &- lower) < UInt(DiscreteMath.maxTerms) else {
            throw ProbabilityError.invalidParameter("三角分配範圍或眾數")
        }
        let terms = (lower...upper).map { k in
            k <= mode ? log(Double(k - lower + 1) / Double(mode - lower + 1))
                : log(Double(upper - k + 1) / Double(upper - mode + 1))
        }
        return try .init(first: lower, logWeights: terms)
    }

    /// 二項式係數取 dispersion 次方。dispersion = 1 時回到獨立二項試驗。
    public static func conwayMaxwellBinomial(trials n: Int, probability p: Double, dispersion: Double) throws -> Self {
        guard (0..<DiscreteMath.maxTerms).contains(n), (0...1).contains(p), dispersion.isFinite else {
            throw ProbabilityError.invalidParameter("Conway–Maxwell–二項試驗參數")
        }
        if p == 0 || p == 1 { return try .init(first: p == 1 ? n : 0, logWeights: [0]) }
        let odds = log(p) - log1p(-p)
        var terms = [0.0], weight = CompensatedSum()
        for k in 0..<n {
            weight.add(odds + dispersion * ProbabilityMath.logRatio(Double(n - k), Double(k + 1)))
            guard weight.value.isFinite else { throw ProbabilityError.numerical("Conway–Maxwell–二項權重") }
            terms.append(weight.value)
        }
        return try .init(logWeights: terms)
    }

    /// 同時追蹤有限狀態與計數統計量。每輪的統計量至多增加 1。
    private static func binarySequence(
        trials n: Int, states: Int, chance: (Int, Int) -> Double,
        move: (Int, Int, Bool) -> (Int, Int)
    ) throws -> Self {
        let width = n + 1
        try checkSize(width, work: Double(n) * Double(width) * Double(states))
        if n == 0 { return try .init(logWeights: [0]) }
        var row = [Double](repeating: -.infinity, count: states * width)
        row[0] = 0
        for i in 0..<n {
            if i & 63 == 0 { try Task.checkCancellation() }
            var next = [Double](repeating: -.infinity, count: row.count)
            for j in 0..<states {
                let p = chance(i, j)
                for success in [true, false] {
                    let lp = success ? log(p) : log1p(-p)
                    if lp == -.infinity { continue }
                    for k in 0...i where row[j * width + k].isFinite {
                        let (state, value) = move(j, k, success)
                        let index = state * width + value
                        next[index] = ProbabilityMath.logAdd(next[index], lp + row[j * width + k])
                    }
                }
            }
            row = next
        }
        let terms = (0...n).map { k in
            (0..<states).reduce(-Double.infinity) { ProbabilityMath.logAdd($0, row[$1 * width + k]) }
        }
        return try .init(logWeights: terms)
    }

    /// 前一次結果決定下一次成功率的二元馬可夫鏈之成功次數。
    public static func markovBinomial(
        trials n: Int, initialProbability p: Double, successAfterFailure q: Double, successAfterSuccess r: Double
    ) throws -> Self {
        guard (0..<DiscreteMath.maxTerms).contains(n), [p, q, r].allSatisfy({ (0...1).contains($0) }) else {
            throw ProbabilityError.invalidParameter("馬可夫二項試驗參數")
        }
        return try binarySequence(trials: n, states: 2, chance: { i, j in
            i == 0 ? p : (j == 0 ? q : r)
        }) { _, k, success in success ? (1, k + 1) : (0, k) }
    }

    /// n 次獨立伯努利試驗中最長的連續成功次數。
    public static func longestSuccessRun(trials n: Int, probability p: Double) throws -> Self {
        guard (0..<DiscreteMath.maxTerms).contains(n), (0...1).contains(p) else {
            throw ProbabilityError.invalidParameter("連續成功試驗參數")
        }
        return try binarySequence(trials: n, states: n + 1, chance: { _, _ in p }) { j, k, success in
            success ? (j + 1, max(k, j + 1)) : (0, k)
        }
    }

    /// 樣式在固定次數的獨立伯努利試驗中出現的總次數。重疊的樣式分開計數。
    public static func patternCount(_ values: [Bool], trials n: Int, probability p: Double) throws -> Self {
        guard (0..<DiscreteMath.maxTerms).contains(n), !values.isEmpty, (0...1).contains(p) else {
            throw ProbabilityError.invalidParameter("樣式計數參數")
        }
        if values.count > n { return try .init(logWeights: [0]) }
        let matcher = BernoulliPattern(values)
        return try binarySequence(trials: n, states: values.count, chance: { _, _ in p }) { j, k, success in
            let next = matcher.next[j][success ? 1 : 0]
            return next == values.count ? (matcher.restart, k + 1) : (next, k)
        }
    }

    /// 無同秩且排列等機率時，Spearman 的平方秩差總和 Σ(i−π(i))²。
    public static func spearmanSquaredDistance(size n: Int) throws -> Self {
        guard (1...12).contains(n) else { throw ProbabilityError.invalidParameter("Spearman 排列大小") }
        let limit = n * (n * n - 1) / 3, size = 1 << n
        let empty = [Double](repeating: -.infinity, count: limit + 1)
        var row = [[Double]](repeating: empty, count: size)
        row[0][0] = 0
        for used in 0..<(size - 1) {
            if used & 63 == 0 { try Task.checkCancellation() }
            let i = used.nonzeroBitCount
            for j in 0..<n where used & (1 << j) == 0 {
                let next = used | (1 << j), shift = (i - j) * (i - j)
                for k in 0...(limit - shift) where row[used][k].isFinite {
                    row[next][k + shift] = ProbabilityMath.logAdd(row[next][k + shift], row[used][k])
                }
            }
            row[used] = []
        }
        return try .init(logWeights: row[size - 1])
    }

    /// 兩獨立連續樣本在同分配虛無假設下的雙尾 Kolmogorov–Smirnov 統計量乘兩組樣本數之積。
    public static func kolmogorovSmirnov(firstCount: Int, secondCount: Int) throws -> Self {
        try checkSize(firstCount)
        try checkSize(secondCount)
        let n = min(firstCount, secondCount), m = max(firstCount, secondCount), limit = n * m
        try checkSize(limit + 1, work: Double((n + 1) * (m + 1)) * Double(limit + 1))
        let empty = [Double](repeating: -.infinity, count: limit + 1)
        var row = [[Double]](repeating: empty, count: n + 1)
        row[0][0] = 0
        for j in 0...m {
            if j & 63 == 0 { try Task.checkCancellation() }
            for i in 0...n where i + j > 0 {
                let gap = abs(i * m - j * n)
                var next = empty
                for k in 0...limit {
                    let mass = i == 0 ? row[i][k] : ProbabilityMath.logAdd(row[i][k], row[i - 1][k])
                    let target = max(k, gap)
                    next[target] = ProbabilityMath.logAdd(next[target], mass)
                }
                row[i] = next
            }
        }
        return try .init(logWeights: row[n])
    }
}
