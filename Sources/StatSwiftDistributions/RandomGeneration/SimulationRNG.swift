import Foundation

/// 可重設起點的 SplitMix64 亂數產生器，供模擬實驗使用。
public struct SimulationRNG: RandomNumberGenerator, Sendable {
    private var state: UInt64

    public init(seed: UInt64) {
        state = seed
    }

    public mutating func next() -> UInt64 {
        state &+= 0x9e3779b97f4a7c15
        return Self.mix(state)
    }

    /// 將整數種子混合成各條模擬序列的起始狀態。
    public static func mix(_ value: UInt64) -> UInt64 {
        var z = value
        z = (z ^ (z >> 30)) &* 0xbf58476d1ce4e5b9
        z = (z ^ (z >> 27)) &* 0x94d049bb133111eb
        return z ^ (z >> 31)
    }

    /// 取 2^52 個等寬小區間的中點，確保 u 和 1 − u 都在 (0, 1)。
    public mutating func uniform() -> Double {
        (Double(next() >> 12) + 0.5) * 0x1p-52
    }

    /// 拒絕最前面不足一組的整數，讓每個餘數有相同的出現機率。
    public mutating func integer(lessThan upperBound: Int) throws -> Int {
        guard upperBound > 0 else { throw SimulationError.invalidUpperBound }
        let n = UInt64(upperBound)
        let threshold = (0 &- n) % n
        var word = next()
        while word < threshold { word = next() }
        return Int(word % n)
    }

    /// Box–Muller 轉換。每次恰好使用兩個均勻亂數。
    public mutating func standardNormal() -> Double {
        sqrt(-2 * log(uniform())) * cos(2 * .pi * uniform())
    }

    public mutating func normal(mean: Double, standardDeviation: Double) throws -> Double {
        guard mean.isFinite, standardDeviation.isFinite, standardDeviation > 0 else {
            throw SimulationError.invalidNormalParameters
        }
        let x = mean.addingProduct(standardDeviation, standardNormal())
        guard x.isFinite else { throw SimulationError.numericalOverflow }
        return x
    }

    public mutating func exponential(rate: Double) throws -> Double {
        guard rate.isFinite, rate > 0 else { throw SimulationError.invalidRate }
        let x = -log(uniform()) / rate
        guard x.isFinite else { throw SimulationError.numericalOverflow }
        return x
    }

    public mutating func bernoulli(probability: Double) throws -> Bool {
        guard (0...1).contains(probability) else { throw SimulationError.invalidProbability }
        return uniform() < probability
    }

    /// 逐次進行獨立伯努利試驗，適用於中小型樣本。
    public mutating func binomial(trials: Int, probability: Double) throws -> Int {
        guard trials >= 0 else { throw SimulationError.invalidTrialCount }
        guard (0...1).contains(probability) else { throw SimulationError.invalidProbability }
        if probability == 0 { return 0 }
        if probability == 1 { return trials }
        var successes = 0
        for _ in 0..<trials where uniform() < probability { successes += 1 }
        return successes
    }
}
