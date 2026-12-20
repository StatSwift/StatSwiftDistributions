import Foundation

public enum NoncentralChiSquaredMethod: Sendable {
    case automatic
    case normalShift
    case poissonMixture
}

extension SimulationRNG {
    /// 附錄 A.6。若 Y 的 Gamma 速率為 scale，則 1/Y 為此逆伽瑪分布。
    public mutating func inverseGamma(shape: Double, scale: Double) throws -> Double {
        try RandomMath.checkLocationScale(0, scale)
        return try RandomMath.positive(exp(log(scale) - logUnitGamma(shape)))
    }

    public mutating func chiSquared(degreesOfFreedom nu: Double) throws -> Double {
        try RandomMath.checkDegrees(nu)
        return try gamma(shape: nu / 2, rate: 0.5)
    }

    /// 附錄 A.7、例 2.14。非中央參數為各標準常態位移的平方和。
    public mutating func noncentralChiSquared(
        degreesOfFreedom nu: Double, noncentrality: Double,
        method: NoncentralChiSquaredMethod = .automatic
    ) throws -> Double {
        try RandomMath.checkDegrees(nu)
        guard noncentrality.isFinite && noncentrality >= 0 else { throw RandomGenerationError.invalidNoncentrality }
        if method == .normalShift || (method == .automatic && nu >= 1) {
            guard nu >= 1 else { throw RandomGenerationError.invalidDegreesOfFreedom }
            let z = standardNormal() + sqrt(noncentrality)
            let remainder = nu == 1 ? 0 : try chiSquared(degreesOfFreedom: nu - 1)
            return try RandomMath.finite(remainder.addingProduct(z, z))
        }
        let additional = try poisson(rate: noncentrality / 2)
        return try chiSquared(degreesOfFreedom: nu + 2 * Double(additional))
    }

    /// 附錄 A.5。兩個相互獨立的卡方各除以自由度後取比值。
    public mutating func fisherF(
        numeratorDegreesOfFreedom m: Double, denominatorDegreesOfFreedom n: Double
    ) throws -> Double {
        try RandomMath.checkDegrees(m)
        try RandomMath.checkDegrees(n)
        let numerator = try logUnitGamma(m / 2) - log(m / 2)
        let denominator = try logUnitGamma(n / 2) - log(n / 2)
        return try RandomMath.positive(exp(numerator - denominator))
    }

    /// 習題 2.6(c)。兩個自由度都是偶數時，以兩組指數亂數的樣本平均數取比值。
    public mutating func fisherFByExponentialSums(
        numeratorDegreesOfFreedom m: Int, denominatorDegreesOfFreedom n: Int
    ) throws -> Double {
        guard m > 0, n > 0, m.isMultiple(of: 2), n.isMultiple(of: 2) else {
            throw RandomGenerationError.invalidDegreesOfFreedom
        }
        let a = try erlang(shape: m / 2) / Double(m / 2)
        let b = try erlang(shape: n / 2) / Double(n / 2)
        return try RandomMath.positive(a / b)
    }

    /// 附錄 A.4。scale 為尺度，當自由度大於 2 時標準差為 scale × √(ν/(ν−2))。
    public mutating func studentT(
        degreesOfFreedom nu: Double, location: Double = 0, scale: Double = 1
    ) throws -> Double {
        try RandomMath.checkLocationScale(location, scale)
        let factor = try studentScale(nu, scale: scale)
        return try RandomMath.finite(location.addingProduct(factor, standardNormal()))
    }

    mutating func studentScale(_ nu: Double, scale: Double = 1) throws -> Double {
        try RandomMath.checkDegrees(nu)
        let logScale = try log(scale) + 0.5 * (log(nu / 2) - logUnitGamma(nu / 2))
        return try RandomMath.positive(exp(logScale))
    }

    /// 習題 2.40(c)。X = −log(Y)，其中 Y 的 Gamma 形狀與速率皆為 shape。
    public mutating func generalizedGumbel(shape: Double) throws -> Double {
        try RandomMath.finite(log(shape) - logUnitGamma(shape))
    }
}
