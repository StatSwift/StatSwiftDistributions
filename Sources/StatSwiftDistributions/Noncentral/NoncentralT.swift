import Foundation

struct NoncentralT {
    let df, delta: Double

    func logDensity(_ x: Double) throws -> Double {
        if delta == 0 { return try ContinuousDistribution.studentT(degreesOfFreedom: df).logDensity(at: x) }
        if x == 0 {
            let shape = df / 2
            let logMeanS = DistributionFunctions.logBetaNormalizer(shape, 0.5) + 0.5 * (log(Double.pi) - log(shape))
            return logMeanS - ProbabilityMath.halfLogTwoPi - 0.5 * delta * delta
        }
        return try integrate(abs(x), shift: x < 0 ? -delta : delta, target: .density)
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        if delta == 0 { return try ContinuousDistribution.studentT(degreesOfFreedom: df).tails(at: x) }
        if x == 0 { return try ProbabilityMath.normalTails(-delta) }
        let shift = x < 0 ? -delta : delta
        // 利用 −T(δ) 與 T(−δ) 同分配。先算預期較小的一尾，必要時改對另一尾積分。
        var upper = abs(x) >= shift
        var value = try integrate(abs(x), shift: shift, target: upper ? .upper : .lower)
        if value > log(0.75) {
            upper.toggle()
            value = try integrate(abs(x), shift: shift, target: upper ? .upper : .lower)
        }
        return try .fromLog(value, upper: (x < 0) != upper)
    }

    func moments() throws -> DistributionMoments {
        try StudentScale(df).moments(numeratorMean: delta, numeratorVariance: 1)
    }

    private enum Target { case density, lower, upper }

    /// φ(z)/Φ(z)。負的大引數用 Mills 比的連分數，以免兩個平方項相消。
    private func normalRatio(_ z: Double) throws -> Double {
        if z < -16 {
            var tail = 0.0
            for k in (1...12).reversed() { tail = Double(k) / (-z + tail) }
            return -z + tail
        }
        return try exp(-0.5 * z * z - ProbabilityMath.halfLogTwoPi - ProbabilityMath.normalTails(z).logLower)
    }

    /// 給定 S 後，左右尾分別為 Φ(xS−δ)、Φ(δ−xS)，密度為 Sφ(xS−δ)。
    /// 在 u = log S 上積分，找出含變數變換因子後的峰值，避免遠尾時取樣節點錯過峰頂。
    private func integrate(_ x: Double, shift: Double, target: Target) throws -> Double {
        if df < 0.1 { return try integrateNumerator(x, shift, target) }
        let scale = StudentScale(df), logX = log(x)
        func argument(_ u: Double) -> (Double, Double) {
            if abs(u) < 0.5 { return (x * exp(u), (x - shift).addingProduct(x, expm1(u))) }
            let product = abs(u) < 680 ? x * exp(u) : exp(logX + u)
            return (product, product - shift)
        }
        func slope(_ u: Double) throws -> Double {
            let (product, z) = argument(u)
            if product == .infinity { return -.infinity }
            let v = -df * expm1(2 * u)
            switch target {
            case .density: return v + 1 - z * product
            case .lower: return try v + product * normalRatio(z)
            case .upper: return try v - product * normalRatio(-z)
            }
        }
        var l = -2_048.0, r = 2_048.0
        for _ in 0..<80 {
            let mid = (l + r) / 2
            let gradient = try slope(mid)
            if gradient == 0 { l = mid; r = mid; break }
            if gradient < 0 { r = mid } else { l = mid }
        }
        let center = (l + r) / 2
        let (atCenter, difference) = argument(center)
        return try StatisticIntegral.logIntegral(center: 0, width: 1 / sqrt(max(1, df))) { offset in
            let u = center + offset
            let z = abs(offset) < 0.5 ? difference.addingProduct(atCenter, expm1(offset)) : argument(u).1
            let weight = scale.logWeight(u)
            switch target {
            case .density: return weight + u - 0.5 * z * z - ProbabilityMath.halfLogTwoPi
            case .lower: return try weight + ProbabilityMath.normalTails(z).logLower
            case .upper: return try weight + ProbabilityMath.normalTails(z).logUpper
            }
        }
    }

    /// 自由度很小時 log S 的左尾極長。改在正的分子 R = Z+δ 上積分，
    /// 並將所有 R ≤ 0 的機率 Φ(−δ) 單獨加回下尾。
    private func integrateNumerator(_ x: Double, _ shift: Double, _ target: Target) throws -> Double {
        let shape = df / 2, logX = log(x)
        let logScale = target == .upper ? 0 : 0.5 * ProbabilityMath.softplus(log(df) - 2 * logX)
        let scaled = shift * exp(-logScale)
        let power = target == .density ? 1 + df : 1
        // 令 u = log R。由 R^power exp(−(R−δ)²/2 − c R²) 定位積分中心。
        let center = asinh(scaled / (2 * sqrt(power))) + 0.5 * log(power) - logScale
        let start = exp(center)
        let width = 1 / hypot(1, max(0, scaled))
        let value = try StatisticIntegral.logIntegral(center: 0, width: width) { offset in
            let u = center + offset
            let z = abs(offset) < 0.5 ? (start - shift).addingProduct(start, expm1(offset)) : exp(u) - shift
            let weight = u - ProbabilityMath.halfLogTwoPi - 0.5 * z * z
            let logV = log(shape) + 2 * (u - logX)
            if target == .density {
                return weight + log(2.0) - logX + ProbabilityMath.gammaFront(shape, z: exp(logV), logZ: logV)
            }
            let t = try ProbabilityMath.gammaTails(shape, z: exp(logV), logZ: logV)
            return weight + (target == .lower ? t.logUpper : t.logLower)
        }
        if target != .lower { return value }
        return try ProbabilityMath.logAdd(ProbabilityMath.normalTails(-shift).logLower, value)
    }
}
