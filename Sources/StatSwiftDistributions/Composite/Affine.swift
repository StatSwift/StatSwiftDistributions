import Foundation

private func affineMoments(
    _ input: DistributionMoments, location: Double, scale: Double
) throws -> DistributionMoments {
    let mean = input.mean.map { location.addingProduct(scale, $0) }
    let variance = input.variance.map { scale * (scale * $0) }
    return try .init(mean, variance)
}

/// Y = location + scale × X。尺度可為負，密度使用雅可比的絕對值。
public struct AffineContinuous: ContinuousLaw {
    public let base: any ContinuousLaw
    public let location: Double
    public let scale: Double

    public init(_ base: any ContinuousLaw, location: Double = 0, scale: Double = 1) throws {
        guard location.isFinite, scale.isFinite, scale != 0 else {
            throw ProbabilityError.invalidParameter("仿射位置或非零尺度")
        }
        _ = try base.quantile(0)
        self.base = base
        self.location = location
        self.scale = scale
    }

    private func inverse(_ y: Double) throws -> Double {
        try CompositeProbability.check(y)
        let x = y - location
        return x.isFinite ? x / scale : y / scale - location / scale
    }

    private func transform(_ x: Double) throws -> Double {
        let y = location.addingProduct(scale, x)
        return x.isInfinite ? y : try CompositeProbability.finite(y)
    }

    public func logDensity(at x: Double) throws -> Double {
        try base.logDensity(at: inverse(x)) - log(abs(scale))
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        let t = try base.tails(at: inverse(x))
        return scale > 0 ? t : t.reversed
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let target = try CompositeTarget(p, upperTail: upperTail)
        if scale > 0 { return try transform(base.quantile(p, upperTail: upperTail)) }
        // 若支撐集不連通，直接反射分位數會選到平坦區間的另一端。
        return try target.real(lower: transform(base.quantile(1)), upper: transform(base.quantile(0)),
                               tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments {
        try affineMoments(base.moments(), location: location, scale: scale)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        try transform(base.sample(using: &rng))
    }
}

/// 整數格點上的 Y = location + scale × X。變換後不在格點上的值質量為零。
public struct AffineInteger: IntegerLaw {
    public let base: any IntegerLaw
    public let location: Int
    public let scale: Int

    public init(_ base: any IntegerLaw, location: Int = 0, scale: Int = 1) throws {
        guard scale != 0 else { throw ProbabilityError.invalidParameter("整數仿射尺度") }
        _ = try base.tails(at: 0)
        self.base = base
        self.location = location
        self.scale = scale
    }

    private func transform(_ x: Int) throws -> Int {
        // 保留乘積的高位，先加位移再判斷結果能否表示。
        let (high, low) = x.multipliedFullWidth(by: scale)
        let (word, carry) = low.addingReportingOverflow(UInt(bitPattern: location))
        let y = Int(bitPattern: word)
        guard high + (location < 0 ? -1 : 0) + (carry ? 1 : 0) == (y < 0 ? -1 : 0) else {
            throw ProbabilityError.numerical("整數仿射變換")
        }
        return y
    }

    private enum Quotient {
        case below, above, finite(Int, exact: Bool)
    }

    /// 計算 floor((k − location) / scale)，以無號數保存跨越整個 Int 範圍的距離。
    private func inverse(_ k: Int) -> Quotient {
        let distance = UInt(bitPattern: max(k, location) &- min(k, location))
        let (q, r) = distance.quotientAndRemainder(dividingBy: scale.magnitude)
        let exact = r == 0
        if (k < location) == (scale < 0) {
            guard let x = Int(exactly: q) else { return .above }
            return .finite(x, exact: exact)
        }
        let magnitude = q + (exact ? 0 : 1)
        if magnitude > Int.min.magnitude { return .below }
        return .finite(Int(bitPattern: 0 &- magnitude), exact: exact)
    }

    public func logProbability(of k: Int) throws -> Double {
        guard case .finite(let x, true) = inverse(k) else { return -.infinity }
        return try base.logProbability(of: x)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        switch inverse(k) {
        case .above: return scale > 0 ? .above : .below
        case .below: return scale > 0 ? .below : .above
        case .finite(let x, let exact):
            if scale > 0 { return try base.tails(at: x) }
            if exact && x == Int.min { return .above }
            return try base.tails(at: exact ? x - 1 : x).reversed
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let target = try CompositeTarget(p, upperTail: upperTail)
        if scale > 0 { return try transform(base.quantile(p, upperTail: upperTail)) }
        let value = try target.integer(endpoint: { high in
            try transform(base.quantile(high ? 0 : 1))
        }, tails: tails(at:))
        if value == Int.min {
            // 位於 Int.min 的質量與更小、無法表示的尾端必須分開。
            guard case .finite(let x, true) = inverse(Int.min), try target.below(base.tails(at: x).reversed) else {
                throw ProbabilityError.numerical("整數仿射分位數")
            }
        }
        return value
    }

    public func moments() throws -> DistributionMoments {
        try affineMoments(base.moments(), location: Double(location), scale: Double(scale))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        try transform(base.sample(using: &rng))
    }
}
