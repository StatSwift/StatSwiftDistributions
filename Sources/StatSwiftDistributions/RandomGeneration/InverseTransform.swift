import Foundation

extension SimulationRNG {
    /// 定義 2.3。二分搜尋使 F(x) ≥ p 的最小可表示數值，保留跳躍點的左端。
    /// 呼叫端須提供單調的累積分布函數，以及涵蓋所求分位數的有限區間。
    public static func generalizedInverse(
        probability: Double, lower: Double, upper: Double, maxIterations: Int = 2_200,
        cdf: (Double) throws -> Double
    ) throws -> Double {
        guard probability > 0 && probability <= 1 else { throw SimulationError.invalidProbability }
        guard lower.isFinite, upper.isFinite, lower < upper else { throw SimulationError.invalidBounds }
        try RandomMath.checkAttempts(maxIterations)
        var a = lower, b = upper
        var left = try cdf(a), right = try cdf(b)
        guard 0 <= left, left <= right, right <= 1 else { throw RandomGenerationError.invalidCDF }
        guard probability <= right else { throw RandomGenerationError.unbracketedProbability }
        if left >= probability { return a }
        for _ in 0..<maxIterations {
            if a.nextUp >= b { return b }
            let x = RandomMath.interpolate(a, b, 0.5)
            let raw = try cdf(x)
            // 數學函式庫在相鄰浮點數上可能相差數個末位，例如常態尾端的 erfc。
            guard (0...1).contains(raw), left - raw <= 8 * left.ulp, raw - right <= 8 * right.ulp else {
                throw RandomGenerationError.invalidCDF
            }
            let p = min(right, max(left, raw))
            if p < probability {
                a = x
                left = p
            } else {
                b = x
                right = p
            }
        }
        if a.nextUp >= b { return b }
        throw RandomGenerationError.attemptLimitExceeded(maxIterations)
    }

    /// 已知分位數函數時，直接傳入開區間 (0, 1) 的均勻亂數。
    public mutating func inverseTransform(quantile: (Double) throws -> Double) throws -> Double {
        try RandomMath.finite(quantile(uniform()))
    }

    public mutating func inverseTransform(
        lower: Double, upper: Double, maxIterations: Int = 2_200,
        cdf: (Double) throws -> Double
    ) throws -> Double {
        try Self.generalizedInverse(
            probability: uniform(), lower: lower, upper: upper, maxIterations: maxIterations, cdf: cdf
        )
    }

    /// 有限混合，傳入的成分索引從 0 起算。
    public mutating func mixture<Value>(
        weights: [Double], component: (Int, inout SimulationRNG) throws -> Value
    ) throws -> Value {
        let index = try DiscreteSampler(weights: weights).sample(using: &self)
        return try component(index, &self)
    }

    /// 先抽潛在變數，再由條件分布抽樣，亦適用於連續混合。
    public mutating func mixture<Latent, Value>(
        latent: (inout SimulationRNG) throws -> Latent,
        conditional: (Latent, inout SimulationRNG) throws -> Value
    ) rethrows -> Value {
        let value = try latent(&self)
        return try conditional(value, &self)
    }

    public mutating func uniform(lower: Double, upper: Double) throws -> Double {
        guard lower.isFinite, upper.isFinite, lower.nextUp < upper else { throw SimulationError.invalidBounds }
        return RandomMath.interpolate(lower, upper, uniform())
    }
}

/// 例 2.10。建立一次累積機率表，可重複以二分搜尋抽取索引。
public struct DiscreteSampler: Sendable {
    private let cumulative: [Double]
    private let lastPositive: Int

    public init(weights: [Double]) throws {
        guard let maximum = weights.max(), maximum > 0,
              let end = weights.lastIndex(where: { $0 > 0 }),
              weights.allSatisfy({ $0.isFinite && $0 >= 0 }) else {
            throw RandomGenerationError.invalidWeights
        }
        self.init(scaled: weights.map { $0 / maximum }, end: end)
    }

    public init(logWeights: [Double]) throws {
        guard let maximum = logWeights.max(), maximum.isFinite,
              let end = logWeights.lastIndex(where: \.isFinite),
              logWeights.allSatisfy({ $0.isFinite || $0 == -.infinity }) else {
            throw RandomGenerationError.invalidWeights
        }
        self.init(scaled: logWeights.map { exp($0 - maximum) }, end: end)
    }

    private init(scaled: [Double], end: Int) {
        lastPositive = end
        let total = compensatedSum(scaled)
        var sum = 0.0, error = 0.0, last = 0.0
        cumulative = scaled.indices.map { i in
            if i >= end { return 1 }
            let weight = scaled[i]
            guard weight > 0 else { return last }
            let corrected = weight - error
            let next = sum + corrected
            error = (next - sum) - corrected
            sum = next
            last = max(last, min(1, sum / total))
            return last
        }
    }

    public func quantile(_ probability: Double) throws -> Int {
        guard probability > 0 && probability <= 1 else { throw SimulationError.invalidProbability }
        return probability == 1 ? lastPositive : index(probability)
    }

    public func sample(using rng: inout SimulationRNG) -> Int { index(rng.uniform()) }

    private func index(_ u: Double) -> Int {
        var left = 0, right = cumulative.count - 1
        while left < right {
            let middle = left + (right - left) / 2
            if cumulative[middle] >= u { right = middle } else { left = middle + 1 }
        }
        return left
    }
}

/// 第 2.6.3 節。以梯形面積選段，再精確反解段內的線性密度。
/// 只給原密度在節點的值時，抽到的是線性內插近似分布。
public struct PiecewiseLinearDensity: Sendable {
    private let knots: [Double]
    private let heights: [Double]
    private let segments: DiscreteSampler

    public init(knots: [Double], heights: [Double]) throws {
        guard knots.count >= 2, knots.count == heights.count else { throw RandomGenerationError.invalidDimension }
        guard heights.allSatisfy({ $0 >= 0 && $0.isFinite }) else { throw RandomGenerationError.invalidWeights }
        let logAreas = try (1..<knots.count).map { i -> Double in
            let a = knots[i - 1], b = knots[i]
            guard a.nextUp < b && (b - a).isFinite else { throw SimulationError.invalidBounds }
            return log(b - a) + RandomMath.logSum(log(heights[i - 1]), log(heights[i]))
        }
        self.knots = knots
        self.heights = heights
        segments = try DiscreteSampler(logWeights: logAreas)
    }

    public func sample(using rng: inout SimulationRNG) -> Double {
        let i = segments.sample(using: &rng)
        let scale = max(heights[i], heights[i + 1])
        let a = heights[i] / scale, b = heights[i + 1] / scale
        let u = rng.uniform()
        let fraction = u * (a + b) / (a + sqrt((1 - u) * a * a + u * b * b))
        return RandomMath.interpolate(knots[i], knots[i + 1], fraction)
    }
}
