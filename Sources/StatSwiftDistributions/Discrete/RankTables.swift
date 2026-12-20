import Foundation

extension DiscreteMassTable {
    private static func checkSample(_ n: Int) throws {
        guard (0...DiscreteMath.limit).contains(n) else { throw ProbabilityError.invalidParameter("樣本數") }
    }

    /// 無同秩且無零差的 Wilcoxon 正符號秩和。每個秩獨立地以 1/2 機率選入。
    public static func wilcoxonSignedRank(size n: Int) throws -> Self {
        try checkSize(n)
        let total = n * (n + 1) / 2
        try checkSize(total + 1, work: Double(n * (n - 1) * (n + 1)) / 6 + Double(n))
        var terms = [Double](repeating: -.infinity, count: total + 1)
        terms[0] = 0
        var last = 0
        for i in 1...n {
            for k in (0...last).reversed() {
                terms[k + i] = ProbabilityMath.logAdd(terms[k + i], terms[k])
            }
            last += i
        }
        return try .init(logWeights: terms)
    }

    /// 無同秩、兩組可交換時的 Mann–Whitney U。秩和減去第一組的最小秩和即為 U。
    public static func mannWhitney(firstCount: Int, secondCount: Int) throws -> Self {
        try checkSize(firstCount)
        try checkSize(secondCount)
        let n = min(firstCount, secondCount), m = max(firstCount, secondCount)
        let work = Double(n * (n + 1)) * Double(m * (m + 1)) / 4 + Double(n * m)
        try checkSize(n * m + 1, work: work)
        // 加入最後一個第一組元素時增加 j 個跨組配對，加入第二組元素時 U 不變。
        var row = [[Double]](repeating: [0], count: n + 1)
        for j in 1...m {
            for i in 1...n {
                row[i].append(contentsOf: repeatElement(-Double.infinity, count: i))
                for k in row[i - 1].indices {
                    row[i][j + k] = ProbabilityMath.logAdd(row[i][j + k], row[i - 1][k])
                }
            }
        }
        return try .init(logWeights: row[n])
    }

    /// 給定兩種標記的個數，隨機排列中相同標記連續出現的區段數。
    public static func runs(firstCount a: Int, secondCount b: Int) throws -> Self {
        try checkSample(a)
        try checkSample(b)
        if a == 0 || b == 0 { return try .init(first: max(a, b) == 0 ? 0 : 1, logWeights: [0]) }
        try checkSize(2 * min(a, b))
        // r 個連續區段將 a 個元素切成正整數組合，共 C(a−1,r−1) 種。
        var terms = [Double](), even = CompensatedSum()
        for r in 1...min(a, b) {
            terms.append(even.value + log(2.0))
            let left = Double(a - r) / Double(r), right = Double(b - r) / Double(r)
            terms.append(even.value + log(left + right))
            if min(a, b) > r { even.add(log(left) + log(right)) }
        }
        return try .init(first: 2, logWeights: terms)
    }

    /// 均勻隨機排列的固定點數。錯排比例滿足二階遞迴。
    public static func fixedPoints(size n: Int) throws -> Self {
        try checkSample(n)
        try checkSize(n + 1)
        var derangements = [1.0, 0.0]
        if n >= 2 {
            for i in 2...n {
                let previous = derangements[i - 1]
                derangements.append(previous + (derangements[i - 2] - previous) / Double(i))
            }
        }
        let logs = (0...n).map { log(derangements[n - $0]) - DistributionFunctions.logGammaPositive(Double($0 + 1)) }
        return try .init(logWeights: logs)
    }

    private static func convolveUniform(_ terms: [Double], count: Int) -> [Double] {
        var result = [Double](repeating: -.infinity, count: terms.count + count - 1)
        for i in terms.indices {
            for j in i..<(i + count) { result[j] = ProbabilityMath.logAdd(result[j], terms[i]) }
        }
        return result
    }

    /// 均勻隨機排列的逆序數。第 i 個元素的插入位置獨立且均勻。
    public static func inversions(size n: Int) throws -> Self {
        try checkSample(n)
        if n <= 1 { return try .init(logWeights: [0]) }
        try checkSize(n)
        let length = n * (n - 1) / 2 + 1
        try checkSize(length, work: Double(length) * Double(n * (n + 1) / 2))
        var terms = [0.0]
        for i in 2...n { terms = convolveUniform(terms, count: i) }
        return try .init(logWeights: terms)
    }

    /// 多顆公平骰子點數之和。每顆骰子取值 1 到 sides。
    public static func diceSum(dice: Int, sides: Int) throws -> Self {
        try checkSample(dice)
        try checkSize(sides)
        if dice == 0 || sides == 1 { return try .init(first: dice, logWeights: [0]) }
        try checkSize(dice)
        let length = dice * (sides - 1) + 1
        let work = Double(dice * sides) * (1 + Double((dice - 1) * (sides - 1)) / 2)
        try checkSize(length, work: work)
        var terms = [0.0]
        for _ in 0..<dice { terms = convolveUniform(terms, count: sides) }
        return try .init(first: dice, logWeights: terms)
    }
}
