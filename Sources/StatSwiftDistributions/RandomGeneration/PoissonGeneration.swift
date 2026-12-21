import Foundation

public enum PoissonGenerationMethod: Sendable {
    /// 速率小於 30 選乘積法，否則選保守上界的 Atkinson 法。
    case automatic
    case product
    case inversion
    /// A.6 原來的經驗內插常數。
    case atkinson
    /// 保留相同邏輯斯提議，改用指數傾斜推得的上界。
    case atkinsonConservative
}

extension SimulationRNG {
    /// 附錄 A.12。速率 0 視為集中在 0 的退化分布。
    public mutating func poisson(
        rate: Double, method: PoissonGenerationMethod = .automatic, maxAttempts: Int = 100_000
    ) throws -> Int {
        guard rate.isFinite && rate >= 0 else { throw SimulationError.invalidRate }
        guard rate <= 0x1p52 else { throw RandomGenerationError.unsupportedMagnitude }
        try RandomMath.checkAttempts(maxAttempts)
        if rate == 0 { return 0 }
        switch method {
        case .automatic where rate < 30, .product:
            // A.10。用對數乘積等價的指數等待時間，避免 exp(−λ) 下溢。
            var arrival = 0.0
            for count in 0..<maxAttempts {
                arrival -= log(uniform())
                if arrival > rate { return count }
            }
            throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
        case .inversion:
            return try PoissonInversionTable(rate:rate,maximumTerms:maxAttempts).sample(using:&self)
        case .automatic, .atkinson, .atkinsonConservative:
            guard rate >= 30 else { throw SimulationError.invalidRate }
            return try atkinsonPoisson(rate, interpolated: method == .atkinson, maxAttempts)
        }
    }

    /// A.6。β 是邏輯斯尺度的倒數。把整數部與偏移分開加，以免大速率吃掉半格。
    private mutating func atkinsonPoisson(_ rate: Double, interpolated: Bool, _ limit: Int) throws -> Int {
        let beta = Double.pi / sqrt(3 * rate)
        let c = interpolated ? 0.767 - 3.36 / rate : Self.conservativePoissonConstant(rate, beta)
        let offset = log(c / beta)
        let whole = floor(rate)
        let fraction = rate - whole
        for _ in 0..<limit {
            let u = uniform()
            let logU = log(u), logComplement = log1p(-u)
            let delta = (logU - logComplement) / beta
            let n = whole + floor((fraction + 0.5) + delta)
            guard n >= 0 else { continue }
            // 提議在 x 的對數密度是 log(β) + log(u) + log(1−u)。
            let acceptance = Self.poissonLogMass(n, rate) + offset - logU - logComplement
            guard acceptance <= 0 else { throw RandomGenerationError.invalidEnvelope }
            if log(uniform()) <= acceptance {
                guard let value = Int(exactly: n) else { throw SimulationError.numericalOverflow }
                return value
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(limit)
    }

    /// 對 n = round(x)，1/g(x) ≤ [3 + exp(β/2 + β|n−λ|)]/β。
    /// 把乘上 exp(±β(n−λ)) 的機率質量改寫成另一個 Poisson 質量，再以眾數及 Stirling 下界估計。
    private static func conservativePoissonConstant(_ rate: Double, _ beta: Double) -> Double {
        func bound(_ t: Double) -> Double {
            let mode = floor(rate * exp(t))
            let residual = abs(t) < 0.001
                ? t * t * (0.5 + t * (1.0 / 6 + t * (1.0 / 24 + t * (1.0 / 120 + t / 720))))
                : expm1(t) - t
            return exp(rate * residual) / sqrt(2 * .pi * mode)
        }
        return beta / (3 * bound(0) + exp(beta / 2) * max(bound(beta), bound(-beta)))
    }

    /// 大 n 以偏差項及 Stirling 餘項重排，避免 λ 和 n log(λ) 等大項相消。
    private static func poissonLogMass(_ n: Double, _ rate: Double) -> Double {
        if n < 32 { return -rate + n * log(rate) - lgamma(n + 1) }
        let difference = (rate - n) / n
        let deviance = n * RandomMath.logResidual(difference)
        let q = 1 / (n * n)
        let correction = (1.0 / 12 - q * (1.0 / 360 - q * (1.0 / 1260 - q / 1680))) / n
        return -deviance - 0.5 * log(2 * .pi * n) - correction
    }

}

/// 同一個率可重複使用的卜瓦松反演表。只保存當前均勻亂數解析度所需的支撐範圍。
/// 完整分配的尾端與分位數請使用 CountDistribution.poisson。
public struct PoissonInversionTable: Sendable {
    public let rate: Double
    public let retainedRange: ClosedRange<Int>
    private let sampler: DiscreteSampler?

    /// 從眾數往兩側遞推相對質量，以幾何和分別限制兩側的剩餘質量。
    public init(rate: Double, maximumTerms limit: Int = 100_000) throws {
        guard rate.isFinite && rate >= 0 else { throw SimulationError.invalidRate }
        guard rate <= 0x1p52 else { throw RandomGenerationError.unsupportedMagnitude }
        try RandomMath.checkAttempts(limit)
        self.rate = rate
        guard rate > 0 else {
            retainedRange = 0...0
            sampler = nil
            return
        }
        let mode = Int(rate)
        var weights = [1.0]
        var i = mode, w = 1.0
        while i > 0 {
            let ratio = Double(i) / rate
            if w * ratio < 0x1p-60 * (1 - ratio) { break }
            guard weights.count < limit else { throw RandomGenerationError.attemptLimitExceeded(limit) }
            w *= ratio
            weights.append(w)
            i -= 1
        }
        weights.reverse()
        var k = mode
        w = 1
        while true {
            let ratio = rate / Double(k + 1)
            if w * ratio < 0x1p-60 * (1 - ratio) { break }
            guard weights.count < limit else { throw RandomGenerationError.attemptLimitExceeded(limit) }
            w *= ratio
            weights.append(w)
            k += 1
        }
        retainedRange = i...k
        sampler = try DiscreteSampler(weights: weights)
    }

    /// 正率每次恰好消耗一個均勻亂數。零率固定回傳零，不改變亂數狀態。
    public func sample(using rng: inout SimulationRNG) -> Int {
        guard let sampler else { return 0 }
        return retainedRange.lowerBound + sampler.sample(using:&rng)
    }
}
