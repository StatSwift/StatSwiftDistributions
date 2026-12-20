import Foundation

/// A.7，無導數的適應性拒絕抽樣。目標須在指定區間上具有凹的對數密度。
/// 可沿用同一個實例抽取多筆，目標或參數改變時則須重新建立。
public struct AdaptiveRejectionSampler: Sendable {
    private struct Knot: Sendable {
        let x: Double
        let height: Double

        func slope(to other: Self) -> Double { (other.height - height) / (other.x - x) }
    }

    private var knots: [Knot]
    private let logDensity: @Sendable (Double) throws -> Double
    private let reference: Double
    public let lower: Double
    public let upper: Double
    public let maximumPoints: Int
    public let useSqueeze: Bool
    public private(set) var proposal: PiecewiseExponential
    public private(set) var attempts = 0
    public private(set) var densityEvaluations: Int
    public private(set) var squeezeAcceptances = 0

    public var supportPoints: [Double] { knots.map(\.x) }
    public var logEnvelopeMass: Double { reference + proposal.logNormalizer }

    /// 至少提供三個不同的節點。若左側無界，第一條割線須上升。若右側無界，最後一條須下降。
    public init(
        lower: Double = -.infinity, upper: Double = .infinity,
        initialPoints: [Double], maximumPoints: Int = 128, useSqueeze: Bool = true,
        logDensity: @escaping @Sendable (Double) throws -> Double
    ) throws {
        guard lower.nextUp < upper else { throw SimulationError.invalidBounds }
        guard initialPoints.count >= 3, initialPoints.count <= maximumPoints,
              initialPoints.allSatisfy({ $0.isFinite && lower <= $0 && $0 <= upper }) else {
            throw RandomGenerationError.invalidSupportPoints
        }
        let xs = initialPoints.sorted()
        for i in xs.indices.dropFirst() where xs[i - 1].nextUp >= xs[i] {
            throw RandomGenerationError.invalidSupportPoints
        }
        let heights = try xs.map(logDensity)
        guard heights.allSatisfy(\.isFinite), let reference = heights.max() else {
            throw RandomGenerationError.invalidDensity
        }
        let knots = xs.indices.map { Knot(x: xs[$0], height: heights[$0] - reference) }
        self.lower = lower
        self.upper = upper
        self.knots = knots
        self.maximumPoints = maximumPoints
        self.useSqueeze = useSqueeze
        self.logDensity = logDensity
        self.reference = reference
        densityEvaluations = knots.count
        proposal = try Self.envelope(knots, lower: lower, upper: upper, reference: reference)
    }

    public mutating func sample(using rng: inout SimulationRNG, maxAttempts: Int = 100_000) throws -> Double {
        try RandomMath.checkAttempts(maxAttempts)
        for _ in 0..<maxAttempts {
            attempts += 1
            let (x, top) = try proposal.draw(using: &rng)
            let logU = log(rng.uniform())
            let index = insertionIndex(x)
            let bottom = chord(x, index)
            let tolerance = 64 * max(1, abs(reference), abs(top)).ulp
            guard bottom - top <= tolerance else { throw RandomGenerationError.nonconcaveLogDensity }
            if useSqueeze && logU <= bottom - top {
                squeezeAcceptances += 1
                return x
            }
            densityEvaluations += 1
            let height = try logDensity(x) - reference
            guard height.isFinite || height == -.infinity else { throw RandomGenerationError.invalidDensity }
            guard height - top <= tolerance, bottom == -.infinity || bottom - height <= tolerance else {
                throw RandomGenerationError.nonconcaveLogDensity
            }
            // 無論本輪接受與否，只要已算出密度，就能用來改善下一輪的包絡。
            if height.isFinite && knots.count < maximumPoints,
               index == 0 || knots[index - 1].x.nextUp < x,
               index == knots.count || x.nextUp < knots[index].x {
                var updated = knots
                updated.insert(.init(x: x, height: height), at: index)
                proposal = try Self.envelope(updated, lower: lower, upper: upper, reference: reference)
                knots = updated
            }
            if logU <= height - top { return x }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    private func insertionIndex(_ x: Double) -> Int {
        var left = 0, right = knots.count
        while left < right {
            let middle = (left + right) / 2
            if knots[middle].x < x { left = middle + 1 } else { right = middle }
        }
        return left
    }

    private func chord(_ x: Double, _ index: Int) -> Double {
        guard index > 0 && index < knots.count else { return -.infinity }
        let a = knots[index - 1], b = knots[index]
        return a.height.addingProduct(a.slope(to: b), x - a.x)
    }

    private static func envelope(
        _ knots: [Knot], lower: Double, upper: Double, reference: Double
    ) throws -> PiecewiseExponential {
        let last = knots.count - 1
        let slopes = (0..<last).map { knots[$0].slope(to: knots[$0 + 1]) }
        guard slopes.allSatisfy(\.isFinite) else { throw RandomGenerationError.invalidSupportPoints }
        for i in 1..<last where slopes[i] > slopes[i - 1] {
            let width = min(knots[i].x - knots[i - 1].x, knots[i + 1].x - knots[i].x)
            let tolerance = 64 * max(1, abs(reference), abs(knots[i].height)).ulp
            guard (slopes[i] - slopes[i - 1]) * width <= tolerance else {
                throw RandomGenerationError.nonconcaveLogDensity
            }
        }

        var segments = [PiecewiseExponential.Segment]()
        func add(_ a: Double, _ b: Double, _ anchor: Knot, _ slope: Double) throws {
            guard a < b else { return }
            segments.append(try .init(lower: a, upper: b, slope: slope, anchor: anchor.x, logHeight: anchor.height))
        }
        try add(lower, knots[0].x, knots[0], slopes[0])
        // 首尾兩段只有單側的相鄰割線可供外插。
        try add(knots[0].x, knots[1].x, knots[1], slopes[1])
        for i in 1..<(last - 1) {
            let a = knots[i], b = knots[i + 1]
            let left = slopes[i - 1], right = slopes[i + 1]
            // 取相鄰兩條延長線的較小者。交點用相對位置計算，避免兩個大截距相減。
            if left <= right || slopes[i] >= left {
                try add(a.x, b.x, a, left)
            } else if slopes[i] <= right {
                try add(a.x, b.x, b, right)
            } else {
                let fraction = (slopes[i] - right) / (left - right)
                let split = RandomMath.interpolate(a.x, b.x, fraction)
                if split <= a.x.nextUp {
                    try add(a.x, b.x, b, right)
                } else if split.nextUp >= b.x {
                    try add(a.x, b.x, a, left)
                } else {
                    try add(a.x, split, a, left)
                    try add(split, b.x, b, right)
                }
            }
        }
        try add(knots[last - 1].x, knots[last].x, knots[last - 1], slopes[last - 2])
        try add(knots[last].x, upper, knots[last], slopes[last - 1])
        return try PiecewiseExponential(segments: segments)
    }
}
