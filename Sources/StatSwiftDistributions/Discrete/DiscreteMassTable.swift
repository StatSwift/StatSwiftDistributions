import Foundation

/// 一次建立、可重複查詢與抽樣的有限質量表。兩尾分開累加，保留極小的對數機率。
public struct DiscreteMassTable: IntegerLaw, Equatable {
    /// 有正質量的整數，由小至大排列，不含重複值。
    public let support: [Int]
    private let logs: [Double]
    private let cumulative: [ProbabilityTails]
    private let summary: DistributionMoments

    private init(values: [Int], logWeights: [Double]) throws {
        let indices = logWeights.indices.filter { logWeights[$0] != -.infinity }
        guard let mode = indices.max(by: { logWeights[$0] < logWeights[$1] }),
              logWeights[mode].isFinite else { throw ProbabilityError.numerical("離散權重") }
        let points = indices.map { values[$0] }
        let weights = indices.map { logWeights[$0] - logWeights[mode] }
        let z = compensatedSum(weights.lazy.map { exp($0) })
        let logZ = log(z)
        let masses = weights.map { $0 - logZ }
        var prefix = [Double](), sum = -Double.infinity
        var scaled = CompensatedSum()
        // 一般跳點用補償加總，極小機率則在對數尺度累加。
        func accumulate(_ x: Double) -> Double {
            scaled.add(exp(x))
            if scaled.value > 1e-280 { return log(scaled.value / z) }
            sum = ProbabilityMath.logAdd(sum, x)
            return sum - logZ
        }
        for x in weights { prefix.append(accumulate(x)) }
        var tails = [ProbabilityTails](repeating: .above, count: points.count)
        sum = -.infinity
        scaled = CompensatedSum()
        var right = -Double.infinity
        for i in points.indices.reversed() {
            let left = prefix[i]
            tails[i] = try .fromLog(min(left, right), upper: right < left)
            right = accumulate(weights[i])
        }

        // 先取整數差再轉型，讓 Int.max 前兩點的變異數也能保有精度。
        let origin = values[mode]
        func centered(_ x: Int) -> Double {
            let (diff, overflow) = x.subtractingReportingOverflow(origin)
            return overflow ? Double(x) - Double(origin) : Double(diff)
        }
        var offset = CompensatedSum(), mean = CompensatedSum()
        for i in points.indices {
            let p = exp(weights[i]) / z
            offset.add(centered(points[i]) * p)
            // 分兩段加總，使跨越整個 Int 範圍且異號的質量仍可抵消。
            mean.add(Double(points[i] / 0x1_0000_0000) * 0x1p32 * p)
            mean.add(Double(points[i] % 0x1_0000_0000) * p)
        }
        var variance = CompensatedSum()
        for i in points.indices {
            let d = centered(points[i]) - offset.value
            variance.add(masses[i] < -680 ? exp(masses[i] + 2 * log(abs(d))) : exp(masses[i]) * d * d)
        }
        support = points
        logs = masses
        cumulative = tails
        summary = try .init(mean.value, variance.value)
    }

    init(first: Int = 0, logWeights: [Double]) throws {
        try self.init(values: logWeights.indices.map { first + $0 }, logWeights: logWeights)
    }

    static func checkSize(_ size: Int, work: Double = 0) throws {
        guard (1...DiscreteMath.maxTerms).contains(size), work <= Double(DiscreteMath.maxWork) else {
            throw ProbabilityError.invalidParameter("機率表大小或遞推次數超出上限")
        }
    }

    /// 任意整數與非負權重。重複出現的整數合併權重，不要求總和為 1。
    public static func categorical(values: [Int], weights: [Double]) throws -> Self {
        try checkSize(values.count)
        guard values.count == weights.count, weights.allSatisfy({ $0 >= 0 && $0.isFinite }),
              let maxWeight = weights.max(), maxWeight > 0 else {
            throw ProbabilityError.invalidParameter("類別及權重")
        }
        var totals = [Int: Double]()
        for (value, weight) in zip(values, weights) where weight > 0 {
            let w = ProbabilityMath.logRatio(weight, maxWeight)
            totals[value] = ProbabilityMath.logAdd(totals[value] ?? -.infinity, w)
        }
        let keys = totals.keys.sorted()
        return try .init(values: keys, logWeights: keys.compactMap { totals[$0] })
    }

    /// Benford 首位有效數字，支撐集為 1 到 base−1。
    public static func benford(base: Int = 10) throws -> Self {
        guard base >= 2 else { throw ProbabilityError.invalidParameter("進位基數") }
        try checkSize(base - 1)
        return try .init(first: 1, logWeights: (1..<base).map { log(log1p(1 / Double($0))) })
    }

    /// 有限 Zipf–Mandelbrot。權重正比於 (k + offset) 的負 exponent 次方。
    public static func zipf(maximum: Int, exponent: Double, offset: Double = 0) throws -> Self {
        try checkSize(maximum)
        guard offset.isFinite, offset > -1, exponent >= 0, exponent.isFinite else {
            throw ProbabilityError.invalidParameter("Zipf 指數與位移")
        }
        let logWeights = (0..<maximum).map { -exponent * log1p(Double($0) / (1 + offset)) }
        guard logWeights.last?.isFinite == true else { throw ProbabilityError.numerical("Zipf 對數權重") }
        return try .init(first: 1, logWeights: logWeights)
    }

    private func insertionIndex(_ k: Int) -> Int {
        var l = 0, h = support.count
        while l < h {
            let mid = l + (h - l) / 2
            if support[mid] < k { l = mid + 1 } else { h = mid }
        }
        return l
    }

    public func logProbability(of k: Int) throws -> Double {
        let i = insertionIndex(k)
        return i < support.count && support[i] == k ? logs[i] : -.infinity
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let i = insertionIndex(k)
        if i < support.count && support[i] == k { return cumulative[i] }
        return i == 0 ? .below : cumulative[i - 1]
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let i = try DiscreteMath.quantile(p, upper: upperTail, low: 0, high: support.count - 1) { cumulative[$0] }
        return support[i]
    }

    public func moments() throws -> DistributionMoments { summary }
    public func sample(using rng: inout SimulationRNG) throws -> Int { try quantile(rng.uniform()) }
}
