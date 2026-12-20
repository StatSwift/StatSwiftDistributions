import Foundation

/// 白化後具球對稱的多元分配。尺度矩陣為 Ω，白化半徑為 r = ‖Ω⁻¹ᐟ²(x−μ)‖。
public struct RadialDistribution: VectorLaw {
    public var location: [Double] { affine.location }
    public var scale: [[Double]] { affine.scale }
    public let shape: Double
    private enum Family: Sendable { case powerExponential, pearsonII, slash }
    private let family: Family
    private let affine: AffineVector
    private let constant: Double

    /// 密度與 exp(−rᵖ/2) 成正比。p = 2 為常態。
    public static func powerExponential(location: [Double], scale: [[Double]], power p: Double) throws -> Self {
        try Self(.powerExponential,location,scale,p)
    }

    /// r² 服從 Beta(d/2,shape)，支撐集為 r < 1。
    public static func pearsonII(location: [Double], scale: [[Double]], shape: Double) throws -> Self {
        try Self(.pearsonII,location,scale,shape)
    }

    /// 將標準多元常態除以獨立的 U^(1/shape)，再套用位置和尺度。
    public static func slash(location: [Double], scale: [[Double]], shape: Double) throws -> Self {
        try Self(.slash,location,scale,shape)
    }

    private init(_ family: Family, _ location: [Double], _ scale: [[Double]], _ shape: Double) throws {
        try ProbabilityMath.positive(shape)
        affine = try AffineVector(location,scale)
        self.shape = shape
        self.family = family
        let d = Double(location.count), logRoot = affine.factor.logDeterminant
        let area = SphereMath.logArea(location.count)
        let c: Double
        switch family {
        case .powerExponential:
            let a = d / shape
            c = log(shape) - area - a * log(2.0) - DistributionFunctions.logGammaPositive(a)
        case .pearsonII:
            c = log(2.0) - area + DistributionFunctions.logBetaNormalizer(d/2, shape)
        case .slash:
            c = log(shape) - log(2.0) - d * ProbabilityMath.halfLogTwoPi
        }
        constant = try VectorMath.finite(c - logRoot)
    }

    public var mean: [Double]? {
        if family == .slash && shape <= 1 { return nil }
        return location
    }

    public var covariance: [[Double]]? {
        let d = Double(location.count), multiplier: Double
        switch family {
        case .powerExponential:
            let logSecond = (2 / shape) * log(2.0) + VectorMath.gammaIncrement(d / shape, by: 2 / shape)
            multiplier = exp(logSecond - log(d))
        case .pearsonII: multiplier = 0.5 / (0.5 * d + shape)
        case .slash:
            if shape <= 2 { return nil }
            multiplier = shape / (shape - 2)
        }
        return scale.map { row in row.map { $0 == 0 ? 0 : multiplier * $0 } }
    }

    public func logDensity(at x: [Double]) throws -> Double {
        let r = try SphereMath.length(affine.whiten(x))
        switch family {
        case .powerExponential:
            return try VectorMath.logValue(constant - exp(shape * log(r) - log(2.0)))
        case .pearsonII:
            guard r < 1 else { return -.infinity }
            return try VectorMath.logValue(constant + (shape - 1) * (log1p(-r) + log1p(r)))
        case .slash:
            // ∫₀¹ t^(a−1) exp(−zt) dt = γ(a,z) / zᵃ。小 z 直接算消去 zᵃ 後的級數。
            let a = (Double(x.count) + shape) / 2, z = 0.5 * r * r
            if z < a + 1 {
                var sum = CompensatedSum(1), term = 1.0
                for j in 1...100_000 {
                    term *= z / (a + Double(j))
                    sum.add(term)
                    if term <= Double.ulpOfOne * sum.value {
                        return try VectorMath.logValue(constant - z - log(a) + log(sum.value))
                    }
                }
                throw ProbabilityError.didNotConverge("多元 slash 密度")
            }
            let logZ = 2 * log(r) - log(2.0)
            let lower = try ProbabilityMath.gammaTails(a,z: z,logZ: logZ).logLower
            return try VectorMath.logValue(constant + DistributionFunctions.logGammaPositive(a) + lower - a * logZ)
        }
    }

    public func sample(using rng: inout SimulationRNG) throws -> [Double] {
        let d = Double(location.count)
        switch family {
        case .powerExponential:
            let logR = try (rng.logUnitGamma(d/shape) + log(2.0)) / shape
            let direction = try SphereMath.direction(location.count,using: &rng)
            return try affine.transform(direction,multiplier: RandomMath.positive(exp(logR)))
        case .pearsonII:
            let radius = try sqrt(rng.beta(alpha: d/2,beta: shape))
            let direction = try SphereMath.direction(location.count,using: &rng)
            let y = try affine.transform(direction,multiplier: radius)
            guard try SphereMath.length(affine.whiten(y)) < 1 else {
                throw ProbabilityError.numerical("Pearson 第二類樣本捨入至橢球面")
            }
            return y
        case .slash:
            let multiplier = exp(-log(rng.uniform()) / shape)
            return try affine.transform(location.map { _ in rng.standardNormal() },multiplier: multiplier)
        }
    }
}
