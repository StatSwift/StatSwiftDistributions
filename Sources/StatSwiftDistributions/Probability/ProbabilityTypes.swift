import Foundation

/// 分配參數錯誤和觀測在支撐集外分開處理。後者通常是機率為零。
public enum ProbabilityError: Error, Sendable, Equatable, CustomStringConvertible {
    case invalidParameter(String)
    case invalidObservation(String)
    case numerical(String)
    case didNotConverge(String)

    public var description: String {
        switch self {
        case .invalidParameter(let p): "分配參數無效「\(p)」"
        case .invalidObservation(let p): "觀測值無效「\(p)」"
        case .numerical(let p): "「\(p)」超出可表示的數值範圍"
        case .didNotConverge(let p): "「\(p)」在計算上限內未收斂"
        }
    }
}

public struct DistributionMoments: Sendable, Equatable {
    /// nil 代表不存在有限動差。
    public let mean: Double?
    public let variance: Double?

    init(_ mean: Double?, _ variance: Double?) throws {
        if let mean, !mean.isFinite { throw ProbabilityError.numerical("平均數") }
        if let variance, !variance.isFinite || variance < 0 { throw ProbabilityError.numerical("變異數") }
        self.mean = mean
        self.variance = variance
    }
}

public struct ProbabilityTails: Sendable, Equatable {
    /// log P(X ≤ x)。
    public let logLower: Double
    /// log P(X > x)，離散分配不含恰好等於 x 的質量。
    public let logUpper: Double
    public var lower: Double { exp(logLower) }
    public var upper: Double { exp(logUpper) }

    static let below = ProbabilityTails(logLower: -.infinity, logUpper: 0)
    static let above = ProbabilityTails(logLower: 0, logUpper: -.infinity)

    var reversed: Self { .init(logLower: logUpper, logUpper: logLower) }

    static func fromLog(_ value: Double, upper: Bool = false) throws -> Self {
        guard value <= 0 else { throw ProbabilityError.numerical("對數機率") }
        let tail = value < -log(2.0) ? log1p(-exp(value)) : log(-expm1(value))
        return upper ? .init(logLower: tail, logUpper: value) : .init(logLower: value, logUpper: tail)
    }
}

extension ProbabilityTails {
    /// 傳入較小一尾的對數機率即可，另一尾使用穩定的補機率公式。
    public init(logProbability: Double, upperTail: Bool = false) throws {
        self = try Self.fromLog(logProbability, upper: upperTail)
    }
}

extension DistributionMoments {
    public init(mean: Double?, variance: Double?) throws {
        try self.init(mean, variance)
    }
}

enum ProbabilityMath {
    static let halfLogTwoPi = 0.5 * log(2 * Double.pi)

    static func positive(_ values: Double...) throws {
        guard values.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw ProbabilityError.invalidParameter("需要有限正參數")
        }
    }

    static func logAdd(_ x: Double, _ y: Double) -> Double {
        if x == -.infinity { return y }
        if y == -.infinity { return x }
        return max(x, y) + log1p(exp(-abs(x - y)))
    }

    static func softplus(_ x: Double) -> Double {
        max(0, x) + log1p(exp(-abs(x)))
    }

    /// log(a/b)。兩數接近時避免相消，極端比值改取對數差。
    static func logRatio(_ a: Double, _ b: Double) -> Double {
        if a > 0.5 * b && a < 1.5 * b { return log1p((a - b) / b) }
        return log(a) - log(b)
    }

    static func guardSmall(_ x: Double) -> Double {
        if abs(x) >= 1e-290 { return x }
        return x.sign == .minus ? -1e-290 : 1e-290
    }

    /// log Γ(z) 的 Stirling 餘項，z ≥ 10。參閱 DLMF 5.11.1。
    static func correction(_ z: Double) -> Double {
        let u = 1 / z, t = u * u
        var c = -691.0 / 360360
        c = 1.0 / 1188 + t * c
        c = -1.0 / 1680 + t * c
        c = 1.0 / 1260 + t * c
        c = -1.0 / 360 + t * c
        return u * (1.0 / 12 + t * c)
    }

    /// δ − log(1+δ)。小 δ 用級數保留二次項。
    static func logRemainder(_ delta: Double) -> Double {
        if abs(delta) >= 0.01 { return delta - log1p(delta) }
        var sum = 1.0 / 12.0
        for i in (2...11).reversed() { sum = 1 / Double(i) - delta * sum }
        return delta * delta * sum
    }

    /// k log z − z − log Γ(k)，以對數傳入 z 可保留極小的尾端。
    static func gammaFront(_ k: Double, z: Double, logZ: Double) -> Double {
        if z == .infinity { return -.infinity }
        if k < 10 { return k * logZ - z - DistributionFunctions.logGammaPositive(k) }
        let d = (z - k) / k
        let loss = abs(d) < 0.5 ? k * logRemainder(d) : z - k - k * (logZ - log(k))
        return 0.5 * log(k) - halfLogTwoPi - correction(k) - loss
    }
}
