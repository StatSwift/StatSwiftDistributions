import Foundation

public enum GammaGenerationMethod: Sendable {
    case automatic
    case chengFeast
    case ahrensDieter
    case shapeAugmentation
    case betaExponential
}

extension SimulationRNG {
    /// 附錄 A.2 採速率參數，平均值為 shape / rate。
    public mutating func gamma(
        shape: Double, rate: Double = 1, method: GammaGenerationMethod = .automatic,
        maxAttempts: Int = 100_000
    ) throws -> Double {
        try RandomMath.checkRate(rate)
        let logValue = try logUnitGamma(shape, method: method, maxAttempts: maxAttempts)
        return try RandomMath.positive(exp(logValue - log(rate)))
    }

    /// 在對數尺度保留很小的 Gamma 亂數，供 Beta、Dirichlet 及比值使用。
    mutating func logUnitGamma(
        _ shape: Double, method: GammaGenerationMethod = .automatic, maxAttempts: Int = 100_000
    ) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkAttempts(maxAttempts)
        switch method {
        case .automatic:
            if shape == 1 { return log(-log(uniform())) }
            if shape > 1 { return try logChengFeast(shape, maxAttempts) }
            return try logAhrensDieter(shape, maxAttempts)
        case .chengFeast:
            guard shape > 1 else { throw RandomGenerationError.invalidShape }
            return try logChengFeast(shape, maxAttempts)
        case .ahrensDieter:
            guard shape <= 1 else { throw RandomGenerationError.invalidShape }
            return try logAhrensDieter(shape, maxAttempts)
        case .shapeAugmentation:
            guard shape < 1 else { throw RandomGenerationError.invalidShape }
            let y = try logUnitGamma(1 + shape, maxAttempts: maxAttempts)
            return y + log(uniform()) / shape
        case .betaExponential:
            guard shape < 1 else { throw RandomGenerationError.invalidShape }
            let pair = try johnkLogPair(shape, 1 - shape, maxAttempts)
            return pair.0 - RandomMath.logSum(pair.0, pair.1) + log(-log(uniform()))
        }
    }

    /// A.14。用 W − 1 計算兩個接受條件，避免在形狀很大時相消。
    private mutating func logChengFeast(_ shape: Double, _ limit: Int) throws -> Double {
        let a = shape - 1
        let offset = (1 - (1 / 6.0) / shape) / a
        let strip = 1 / sqrt(shape)
        for _ in 0..<limit {
            let r = uniform(), v = uniform()
            let shift = shape > 2.5 ? strip * (1 - 1.86 * r) : r - v
            let u = shape > 2.5 ? v + shift : r
            guard u > 0 && u < 1 else { continue }
            let w = (1 + offset) * v / u
            let delta = shape > 2.5 ? (offset * v - shift) / u : w - 1
            // log(u) ≤ u − 1，log(w) ≥ 1 − 1/w，故第一式是充分條件。
            let squeezed = a * delta * delta / w <= 2 * (1 - u)
            let residual = w < 0.5 ? (w - 1) - log(w) : RandomMath.logResidual(delta)
            if squeezed || a * residual <= -2 * log(u) {
                return log(a) + (w < 0.5 ? log(w) : log1p(delta))
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(limit)
    }

    /// A.15。形狀 0 < α ≤ 1 時，分別在 (0, 1) 及 [1, ∞) 使用冪次與指數提議。
    private mutating func logAhrensDieter(_ shape: Double, _ limit: Int) throws -> Double {
        let logFactor = log1p(shape / exp(1.0))
        for _ in 0..<limit {
            let u = uniform(), logV = log(uniform())
            let logProduct = logFactor + log(u)
            if logProduct <= 0 {
                let logX = logProduct / shape
                if logV <= -exp(logX) { return logX }
            } else {
                let x = log(shape) - logFactor - log1p(-u)
                if logV <= (shape - 1) * log(x) { return log(x) }
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(limit)
    }

    /// 例 2.7。整數形狀的 Gamma 等於獨立同速率指數亂數之和。
    public mutating func erlang(shape: Int, rate: Double = 1) throws -> Double {
        guard shape > 0 else { throw RandomGenerationError.invalidShape }
        try RandomMath.checkRate(rate)
        var sum = 0.0
        for _ in 0..<shape { sum -= log(uniform()) }
        return try RandomMath.positive(sum / rate)
    }

    /// 例 2.19、習題 2.31–32。省略提議速率時令兩分布的平均數相同。
    public mutating func gammaByRejection(
        shape: Double, rate: Double = 1, proposalShape: Double, proposalRate: Double? = nil,
        maxAttempts: Int = 100_000
    ) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkShape(proposalShape)
        try RandomMath.checkRate(rate)
        try RandomMath.checkAttempts(maxAttempts)
        let b = proposalRate ?? rate * (proposalShape / shape)
        let difference = shape - proposalShape
        guard difference > 0 && b > 0 && b < rate else { throw RandomGenerationError.invalidEnvelope }
        let logMode = log(difference) - log(rate - b)
        for _ in 0..<maxAttempts {
            let logX = try logUnitGamma(proposalShape, maxAttempts: maxAttempts) - log(b)
            let logRatio = logX - logMode
            if log(uniform()) <= difference * (logRatio - expm1(logRatio)) {
                return try RandomMath.positive(exp(logX))
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }

    /// 習題 2.33。有限 Beta 混合只作提議，保留最後的拒絕校正。
    public mutating func rightTruncatedGamma(
        shape: Double, rate: Double = 1, upper: Double, degree: Int = 8, maxAttempts: Int = 100_000
    ) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkRate(rate)
        try RandomMath.checkAttempts(maxAttempts)
        guard upper.isFinite && upper > Double.leastNonzeroMagnitude else { throw SimulationError.invalidBounds }
        guard (0...1_000_000).contains(degree) else { throw SimulationError.invalidSampleCount }
        let b = rate * upper
        if b >= shape {
            // 截斷點在平均數右側時直接拒絕，以免需要過多混合項。
            for _ in 0..<maxAttempts {
                let logX = try logUnitGamma(shape, maxAttempts: maxAttempts) - log(rate)
                if logX < log(upper) { return try RandomMath.positive(min(upper.nextDown, exp(logX))) }
            }
            throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
        }
        var weights = [0.0]
        for k in 0..<degree {
            weights.append(weights[k] + log(b) - log(shape + Double(k + 1)))
        }
        let proposal = try DiscreteSampler(logWeights: weights)
        func logPolynomial(_ t: Double) -> Double {
            var sum = 0.0, term = 0.0
            for i in 0..<degree {
                term += log(t) - log(Double(i + 1))
                sum = RandomMath.logSum(sum, term)
            }
            return sum
        }
        let maximum = logPolynomial(b)
        for _ in 0..<maxAttempts {
            let k = proposal.sample(using: &self)
            let x = try beta(alpha: shape, beta: Double(k + 1), maxAttempts: maxAttempts)
            if log(uniform()) <= -b * x + maximum - logPolynomial(b * (1 - x)) {
                return try RandomMath.positive(min(upper.nextDown, upper * x))
            }
        }
        throw RandomGenerationError.attemptLimitExceeded(maxAttempts)
    }
}
