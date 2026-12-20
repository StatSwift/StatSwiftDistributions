import Foundation

private func isRanking(_ x: [Int]) -> Bool {
    var seen = [Bool](repeating: false, count: x.count)
    for v in x {
        guard x.indices.contains(v), !seen[v] else { return false }
        seen[v] = true
    }
    return true
}

/// Plackett–Luce 完整排名。按獲選順序列出物件編號，編號從 0 起算。
public struct PlackettLuceDistribution: IntegerVectorLaw {
    public let weights: [Double]
    private let logs: [Double]

    public init(weights: [Double]) throws {
        guard !weights.isEmpty, weights.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("排名權重")
        }
        self.weights = weights
        logs = weights.map { log($0) }
    }

    /// 物件編號從 0 起算，名次則以第一名為 1。
    public func rankMoments(of item: Int) throws -> DistributionMoments {
        guard weights.indices.contains(item) else { throw ProbabilityError.invalidObservation("物件編號") }
        let p = logs.map { RandomMath.logistic($0 - logs[item]) }
        var mean = CompensatedSum(1), variance = CompensatedSum()
        for j in weights.indices where j != item {
            mean.add(p[j])
            variance.add(p[j] * RandomMath.logistic(logs[item] - logs[j]))
            // 共用第 i 個指數等待時間的兩個先後指標，其共變異數為 pⱼpₖ wᵢ/(wᵢ+wⱼ+wₖ)。
            let pair = ProbabilityMath.logAdd(logs[item],logs[j])
            for k in 0..<j where k != item {
                let total = ProbabilityMath.logAdd(pair,logs[k])
                variance.add(2 * p[j] * p[k] * exp(logs[item] - total))
            }
        }
        return try DistributionMoments(mean.value,variance.value)
    }

    public func logProbability(of x: [Int]) throws -> Double {
        try VectorCountMath.check(x,dimension: weights.count)
        guard isRanking(x) else { return -.infinity }
        var remaining = -Double.infinity, sum = CompensatedSum()
        for item in x.reversed() {
            let v = logs[item]
            sum.add(-ProbabilityMath.softplus(remaining - v))
            remaining = ProbabilityMath.logAdd(remaining,v)
        }
        return try VectorCountMath.checkedLogMass(sum.value)
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        let times = logs.map { log(-log(rng.uniform())) - $0 }
        return times.indices.sorted { i,j in times[i] == times[j] ? i < j : times[i] < times[j] }
    }
}

/// 以 Kendall 逆序對數為距離的 Mallows 排列分配。機率與 exp(−θ distance) 成正比。
public struct MallowsDistribution: IntegerVectorLaw {
    public let center: [Int]
    public let dispersion: Double
    public let expectedDistance: Double
    public let distanceVariance: Double
    private let ranks: [Int]
    private let cumulative: [Double]
    private let logNormalizer: Double

    public init(center: [Int], dispersion theta: Double) throws {
        guard !center.isEmpty, center.count <= 1_000_000, isRanking(center), theta.isFinite, theta >= 0 else {
            throw ProbabilityError.invalidParameter("中心排列或離散度")
        }
        self.center = center
        dispersion = theta
        var index = center, sums = [Double]()
        var weights = CompensatedSum(), first = CompensatedSum(), second = CompensatedSum()
        var norm = CompensatedSum(), expectation = CompensatedSum(), variance = CompensatedSum()
        for i in center.indices {
            index[center[i]] = i
            let j = Double(i), w = exp(-theta * j)
            weights.add(w)
            first.add(j * w)
            second.add(j * j * w)
            let z = weights.value, m = first.value / z
            sums.append(z)
            norm.add(log(z))
            expectation.add(m)
            variance.add(max(0,(second.value / z).addingProduct(-m,m)))
        }
        ranks = index
        cumulative = sums
        logNormalizer = norm.value
        expectedDistance = expectation.value
        distanceVariance = variance.value
    }

    /// 二元索引樹。每個位置一開始都空著，依序取走指定位置。
    private struct Slots {
        var tree: [Int]

        init(_ n: Int) { tree = (0...n).map { $0 & (-$0) } }

        mutating func remove(_ position: Int) {
            var i = position + 1
            while i < tree.count {
                tree[i] -= 1
                i += i & (-i)
            }
        }

        func before(_ position: Int) -> Int {
            var i = position, count = 0
            while i > 0 {
                count += tree[i]
                i &= i - 1
            }
            return count
        }

        func select(_ rank: Int) -> Int {
            var remaining = rank, position = 0
            var step = 1 << (Int.bitWidth - tree.count.leadingZeroBitCount - 1)
            while step > 0 {
                let next = position + step
                if next < tree.count && tree[next] <= remaining {
                    remaining -= tree[next]
                    position = next
                }
                step >>= 1
            }
            return position
        }
    }

    public func inversionDistance(of x: [Int]) throws -> Int {
        try VectorCountMath.check(x,dimension: center.count)
        guard isRanking(x) else { throw ProbabilityError.invalidObservation("排列") }
        var slots = Slots(center.count), distance = 0
        for item in x {
            distance += slots.before(ranks[item])
            slots.remove(ranks[item])
        }
        return distance
    }

    public func logProbability(of x: [Int]) throws -> Double {
        try VectorCountMath.check(x,dimension: center.count)
        guard isRanking(x) else { return -.infinity }
        return try -logNormalizer - dispersion * Double(inversionDistance(of: x))
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Int] {
        var slots = Slots(center.count), result = center
        for i in center.indices.reversed() {
            let threshold = cumulative[i] * rng.uniform()
            var low = 0, high = i
            while low < high {
                let mid = (low + high) / 2
                if cumulative[mid] < threshold { low = mid + 1 } else { high = mid }
            }
            let position = slots.select(i - low)
            result[position] = center[i]
            slots.remove(position)
        }
        return result
    }
}
