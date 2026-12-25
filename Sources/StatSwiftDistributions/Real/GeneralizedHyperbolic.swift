import Foundation

/// 廣義雙曲分配。給定混合變數 W，X 服從平均 μ + βW、變異數 W 的常態。
///
/// W 服從廣義逆高斯，密度正比於 w^(λ−1) exp(−(δ²/w + γ²w)/2)，γ² = α² − β²。
/// δ = 0 時 W 為形狀 λ、速率 γ²/2 的伽瑪，X 即變異伽瑪分配。
public struct GeneralizedHyperbolicDistribution: ContinuousLaw, Equatable {
    /// λ，混合變數的階數。
    public let order: Double
    /// α，尾端衰減的速率。
    public let steepness: Double
    /// β，正值表示右側的尾端較厚。
    public let asymmetry: Double
    /// δ。
    public let scale: Double
    /// μ。
    public let location: Double
    /// γ = √(α² − β²)。
    private let rate: Double

    /// 須滿足 α > |β|。δ 須為正，λ > 0 時也可為 0。
    public init(
        order: Double, steepness: Double, asymmetry: Double = 0, scale: Double, location: Double = 0
    ) throws {
        guard order.isFinite, steepness.isFinite, scale.isFinite, location.isFinite, steepness > abs(asymmetry) else {
            throw ProbabilityError.invalidParameter("廣義雙曲分配須滿足 α > |β|，各參數須為有限值")
        }
        let rate = sqrt(steepness - asymmetry) * sqrt(steepness + asymmetry)
        try self.init(order, steepness, asymmetry, scale, location, rate: rate)
    }

    private init(_ order: Double, _ alpha: Double, _ beta: Double, _ delta: Double, _ mu: Double, rate: Double) throws {
        guard delta > 0 || (delta == 0 && order > 0) else {
            throw ProbabilityError.invalidParameter("廣義雙曲分配的 δ 須為正。δ = 0 時階數 λ 須為正")
        }
        self.order = order
        steepness = alpha
        asymmetry = beta
        scale = delta
        location = mu
        self.rate = rate
        let squares = rate * rate / 2, product = delta * rate
        guard squares > 0, squares.isFinite, product.isFinite,
              delta == 0 || (product > 0 && (delta / rate).isFinite && delta / rate > 0) else {
            throw ProbabilityError.numerical("廣義雙曲分配的混合參數")
        }
    }

    /// λ = −1/2 的常態逆高斯分配。
    public static func normalInverseGaussian(
        steepness: Double, asymmetry: Double = 0, scale: Double, location: Double = 0
    ) throws -> Self {
        try .init(order: -0.5, steepness: steepness, asymmetry: asymmetry, scale: scale, location: location)
    }

    /// 變異伽瑪分配 X = location + drift·G + standardDeviation·√G·Z，
    /// G 為平均 1、變異數 timeVariance 的伽瑪，Z 為獨立標準常態。
    public static func varianceGamma(
        standardDeviation: Double, drift: Double = 0, timeVariance: Double, location: Double = 0
    ) throws -> Self {
        try ProbabilityMath.positive(standardDeviation, timeVariance)
        guard drift.isFinite, location.isFinite else {
            throw ProbabilityError.invalidParameter("變異伽瑪的位移或位置")
        }
        let beta = drift / standardDeviation / standardDeviation
        let rate = sqrt(2 / timeVariance) / standardDeviation
        let alpha = hypot(rate, beta)
        guard alpha.isFinite, 1 / timeVariance < .infinity else { throw ProbabilityError.numerical("變異伽瑪的參數") }
        return try .init(1 / timeVariance, alpha, beta, 0, location, rate: rate)
    }

    public func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        guard x.isFinite else { return -.infinity }
        let d = x - location, q = hypot(d, scale), index = order - 0.5
        if q == 0 {
            // 變異伽瑪在位置參數的密度，λ ≤ 1/2 時發散。
            guard index > 0 else { return .infinity }
            let bessel = DistributionFunctions.logGammaPositive(index) - index * (2 * log(steepness) - log(2.0))
            return try logMixingConstant() + bessel - ProbabilityMath.halfLogTwoPi
        }
        // αq − βd − δγ 改寫成平方除以正數，避免兩個大數相減。
        let cross = steepness * d - asymmetry * q
        let excess = cross * (cross / (steepness * q - asymmetry * d + scale * rate))
        let bessel = try index * (log(q) - log(steepness)) + PositiveGIG.logScaledBessel(order: index, steepness * q)
        let value = try logMixingConstant() + bessel - ProbabilityMath.halfLogTwoPi - excess
        guard !value.isNaN else { throw ProbabilityError.numerical("廣義雙曲密度") }
        return value
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if !x.isFinite { return x > 0 ? .above : .below }
        return try tails(distance: x - location, constant: logMixingConstant())
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        // 以混合變數的典型標準差為單位，由位置參數起算距離。
        let unit = exp(0.5 * mixingCenter), constant = try logMixingConstant()
        let start = asinh(asymmetry * unit)
        let q = try StatisticQuantile.solve(p, upperTail, lower: -.infinity, start: start) {
            try tails(distance: $0 * unit, constant: constant)
        }
        let x = location + unit * q
        guard x.isFinite || p == 0 || p == 1 else { throw ProbabilityError.numerical("廣義雙曲分位數") }
        return x
    }

    public func moments() throws -> DistributionMoments {
        let m = try mixing.moments()
        guard let mean = m.mean, let variance = m.variance else { throw ProbabilityError.numerical("廣義雙曲動差") }
        return try .init(location + asymmetry * mean, mean + asymmetry * asymmetry * variance)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let w = try mixing.sample(using: &rng)
        return try RandomMath.finite(location + asymmetry * w + sqrt(w) * rng.standardNormal())
    }

    /// 混合變數 W 的分配。
    private var mixing: any ContinuousLaw {
        scale == 0
            ? ContinuousDistribution.gamma(shape: order, rate: rate * rate / 2)
            : PositiveDistribution.generalizedInverseGaussian(
                order: order, concentration: scale * rate, scale: scale / rate
            )
    }

    /// log W 的眾數。
    private var mixingCenter: Double {
        if scale == 0 { return log(2 * order) - 2 * log(rate) }
        return log(scale) - log(rate) + asinh(order / (scale * rate))
    }

    /// 混合密度 c·w^(λ−1) exp(−(δ²/w + γ²w)/2 + δγ) 中 c 的對數。
    private func logMixingConstant() throws -> Double {
        if scale == 0 {
            return order * (2 * log(rate) - log(2.0)) - DistributionFunctions.logGammaPositive(order)
        }
        return try order * (log(rate) - log(scale)) - PositiveGIG.logScaledBessel(order: order, scale * rate)
    }

    /// 對 u = log W 積分條件常態的尾機率。
    private func tails(distance d: Double, constant: Double) throws -> ProbabilityTails {
        let center = mixingCenter
        // 密度的指數在 w = q/α 附近最大，遠尾的積分集中在這裡。
        let far = 0.5 * log(max(hypot(d, scale), .leastNormalMagnitude)) - 0.5 * log(steepness)
        let resolution = 2 / sqrt(1 + abs(asymmetry * d))
        func tail(_ upper: Bool) throws -> Double {
            let sign = upper ? 1.0 : -1.0
            return try PeakIntegral.logIntegral(start: center, step: 1, centers: [2 * far], resolution: resolution) { u in
                let root = exp(0.5 * u)
                let gap = scale / root - rate * root
                let mixing = constant + order * u - 0.5 * gap * gap
                guard mixing > -.infinity else { return -.infinity }
                let z = sign * (d / root - asymmetry * root)
                return try mixing + ProbabilityMath.normalTails(z).logUpper
            }
        }
        var upper = d > asymmetry * exp(center)
        var value = try min(0, tail(upper))
        if value > log(0.75) {
            upper.toggle()
            value = try min(0, tail(upper))
        }
        return try .fromLog(value, upper: upper)
    }
}
