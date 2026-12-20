import Foundation

/// A.17。各區間的對數密度為仿射函數，區間本身可無界，總面積必須有限且為正。
public struct PiecewiseExponential: Sendable {
    public struct Segment: Sendable {
        public let lower: Double
        public let upper: Double
        public let slope: Double
        public let anchor: Double
        public let logHeight: Double

        /// 段內的對數高度為 logHeight + slope × (x − anchor)。
        public init(
            lower: Double, upper: Double, slope: Double, anchor: Double = 0, logHeight: Double = 0
        ) throws {
            guard lower.nextUp < upper, slope.isFinite, anchor.isFinite, logHeight.isFinite else {
                throw RandomGenerationError.invalidEnvelope
            }
            guard (lower.isFinite || slope > 0) && (upper.isFinite || slope < 0) else {
                throw RandomGenerationError.nonintegrableEnvelope
            }
            self.lower = lower
            self.upper = upper
            self.slope = slope
            self.anchor = anchor
            self.logHeight = logHeight
        }

        fileprivate func height(_ x: Double) -> Double {
            if slope == 0 { return logHeight }
            let difference = x - anchor
            if difference.isFinite { return logHeight.addingProduct(slope, difference) }
            return logHeight.addingProduct(-slope, anchor).addingProduct(slope, x)
        }

        private var span: Double {
            if !lower.isFinite || !upper.isFinite { return .infinity }
            let width = upper - lower
            if width.isFinite { return abs(slope) * width }
            return abs(slope) * upper - abs(slope) * lower
        }

        fileprivate var logArea: Double {
            let peak = height(slope > 0 ? upper : lower)
            let width = upper - lower
            if slope == 0 || span == 0 {
                let logWidth = width.isFinite ? log(width) : log(upper / 2 - lower / 2) + log(2.0)
                return peak + logWidth
            }
            return peak + (RandomMath.logComplement(-span) - log(abs(slope)))
        }

        /// 從密度較高的一端量距離，避免直接對可能溢位的端點取指數。
        fileprivate func sample(_ u: Double) throws -> Double {
            if slope == 0 || span < Double.ulpOfOne {
                return RandomMath.interpolate(lower, upper, u)
            }
            let distance = -log1p(u * expm1(-span))
            if lower.isFinite && upper.isFinite && !(upper - lower).isFinite && span.isFinite {
                let fraction = distance / span
                return RandomMath.interpolate(lower, upper, slope > 0 ? 1 - fraction : fraction)
            }
            let delta = distance / abs(slope)
            let x = try RandomMath.finite(slope > 0 ? upper - delta : lower + delta)
            return max(lower.nextUp, min(upper.nextDown, x))
        }
    }

    public let segments: [Segment]
    public let logNormalizer: Double
    private let selector: DiscreteSampler

    public init(segments: [Segment]) throws {
        guard !segments.isEmpty else { throw RandomGenerationError.invalidEnvelope }
        for i in segments.indices.dropFirst() where segments[i - 1].upper > segments[i].lower {
            throw RandomGenerationError.invalidEnvelope
        }
        let logs = segments.map(\.logArea)
        guard logs.allSatisfy(\.isFinite), let maximum = logs.max() else {
            throw RandomGenerationError.nonintegrableEnvelope
        }
        let weights = logs.map { exp($0 - maximum) }
        self.segments = segments
        selector = try DiscreteSampler(weights: weights)
        logNormalizer = try RandomMath.finite(maximum + log(compensatedSum(weights)))
    }

    /// 已正規化的對數密度。各段採左閉右開區間。
    public func logDensity(at x: Double) -> Double {
        guard x.isFinite, let segment = segments.first(where: { $0.lower <= x && x < $0.upper }) else {
            return -.infinity
        }
        return segment.height(x) - logNormalizer
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try draw(using: &rng).value
    }

    func draw(using rng: inout SimulationRNG) throws -> (value: Double, height: Double) {
        let segment = segments[selector.sample(using: &rng)]
        let value = try segment.sample(rng.uniform())
        return try (value, RandomMath.finite(segment.height(value)))
    }
}
