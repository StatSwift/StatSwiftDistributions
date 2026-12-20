import Foundation

/// A.18 的歷史統計模擬用產生器。輸出以 32 位元為一單位，不改變 SimulationRNG 的既有序列。
public struct KISS1993: RandomNumberGenerator, Sendable {
    private var i: UInt32
    private var j: UInt32
    private var k: UInt32

    public init(i: UInt32, j: UInt32, k: UInt32) throws {
        guard j != 0, k > 0 && k < 1 << 31 else { throw RandomGenerationError.invalidSeed }
        self.i = i
        self.j = j
        self.k = k
    }

    public mutating func nextUInt32() -> UInt32 {
        i = i &* 69_069 &+ 23_606_797
        let left32 = j ^ (j << 17)
        let left31 = (k ^ (k << 18)) & 0x7fff_ffff
        j = left32 ^ (left32 >> 15)
        k = left31 ^ (left31 >> 13)
        return i &+ j &+ k
    }

    /// 以兩個相鄰的 32 位元輸出依序組成高、低半部。
    public mutating func next() -> UInt64 {
        let high = UInt64(nextUInt32())
        return (high << 32) | UInt64(nextUInt32())
    }

    /// 以每格中點映射到開區間 (0, 1)。
    public mutating func uniform() -> Double {
        (Double(nextUInt32()) + 0.5) * 0x1p-32
    }
}

/// 例 2.2、習題 2.4 及 2.44 的教學映射。邊際近似均勻仍可能高度相依。
public enum UniformMap {
    public static func tent(_ x: Double) throws -> Double {
        guard (0...1).contains(x) else { throw SimulationError.invalidProbability }
        return 2 * min(x, 1 - x)
    }

    public static func logistic(_ x: Double, multiplier: Double = 4) throws -> Double {
        guard (0...1).contains(x) else { throw SimulationError.invalidProbability }
        guard (0...4).contains(multiplier) else { throw RandomGenerationError.invalidScale }
        return multiplier * x * (1 - x)
    }

    public static func arcsineCDF(_ x: Double) throws -> Double {
        guard (0...1).contains(x) else { throw SimulationError.invalidProbability }
        return 2 * asin(sqrt(x)) / .pi
    }

    public static func congruential(_ x: Double, multiplier: Double) throws -> Double {
        guard (0...1).contains(x) else { throw SimulationError.invalidProbability }
        guard multiplier > 0 && multiplier.isFinite else { throw RandomGenerationError.invalidScale }
        let y = multiplier * x
        return y - floor(y)
    }
}

/// 第 2.1.1、2.6.2 節。分箱次數、落後配對的相關係數與一維星差異度。
public struct UniformDiagnostics: Sendable {
    public let frequencies: [Int]
    public let lagCorrelation: Double?
    public let starDiscrepancy: Double

    public init(sample: [Double], bins: Int = 10, lag: Int = 1) throws {
        guard !sample.isEmpty else { throw SimulationError.emptySample }
        guard (1...1_000_000).contains(bins), lag > 0 else { throw SimulationError.invalidSampleCount }
        var counts = [Int](repeating: 0, count: bins)
        for x in sample {
            guard (0...1).contains(x) else { throw SimulationError.invalidProbability }
            counts[min(Int(x * Double(bins)), bins - 1)] += 1
        }
        frequencies = counts
        var distance = 0.0
        let n = Double(sample.count)
        for (i, x) in sample.sorted().enumerated() {
            distance = max(distance, x - Double(i) / n, Double(i + 1) / n - x)
        }
        starDiscrepancy = distance

        guard sample.count - lag > 1 else {
            lagCorrelation = nil
            return
        }
        let x = sample.dropLast(lag), y = sample.dropFirst(lag)
        let left = compensatedSum(x) / Double(x.count), right = compensatedSum(y) / Double(y.count)
        var xx = 0.0, yy = 0.0, xy = 0.0
        for (a, b) in zip(x, y) {
            xx += (a - left) * (a - left)
            yy += (b - right) * (b - right)
            xy += (a - left) * (b - right)
        }
        lagCorrelation = xx > 0 && yy > 0 ? max(-1, min(1, xy / sqrt(xx) / sqrt(yy))) : nil
    }
}
