import Foundation

public enum BetaGenerationMethod: Sendable {
    case gammaRatio
    case johnk
    case uniformRejection
    case truncatedNormalRejection
    case orderStatistic
    case exponentialSums
}

extension SimulationRNG {
    /// 附錄 A.3、例 2.11、習題 2.23。極端形狀的結果有可能捨入到 0 或 1。
    public mutating func beta(
        alpha: Double, beta: Double, method: BetaGenerationMethod = .gammaRatio,
        maxAttempts: Int = 100_000
    ) throws -> Double {
        try RandomMath.checkShape(alpha)
        try RandomMath.checkShape(beta)
        try RandomMath.checkAttempts(maxAttempts)
        let first: Double, second: Double
        switch method {
        case .gammaRatio:
            first = try logUnitGamma(alpha, maxAttempts: maxAttempts)
            second = try logUnitGamma(beta, maxAttempts: maxAttempts)
        case .johnk:
            (first, second) = try johnkLogPair(alpha, beta, maxAttempts)
        case .uniformRejection, .truncatedNormalRejection:
            return try betaByRejection(
                alpha: alpha, beta: beta, normalProposal: method == .truncatedNormalRejection, limit: maxAttempts
            )
        case .orderStatistic, .exponentialSums:
            guard let a = Int(exactly: alpha), let b = Int(exactly: beta),
                  a <= Int.max - b else { throw RandomGenerationError.invalidShape }
            if method == .orderStatistic {
                return try uniformOrderStatistics(count: a + b - 1, method: .sorting)[a - 1]
            }
            let x = try erlang(shape: a), y = try erlang(shape: b)
            return x / (x + y)
        }
        return try RandomMath.finite(RandomMath.logistic(first - second))
    }

    /// Jöhnk 法兩個冪次的分母分別為 α、β。
    mutating func johnkLogPair(_ alpha: Double, _ beta: Double, _ limit: Int) throws -> (Double, Double) {
        for _ in 0..<limit {
            let x = log(uniform()) / alpha, y = log(uniform()) / beta
            if RandomMath.logSum(x, y) <= 0 { return (x, y) }
        }
        throw RandomGenerationError.attemptLimitExceeded(limit)
    }

    private mutating func betaByRejection(
        alpha: Double, beta: Double, normalProposal: Bool, limit: Int
    ) throws -> Double {
        let a = alpha - 1, b = beta - 1
        guard a >= 0 && b >= 0 else { throw RandomGenerationError.invalidShape }
        let total = a + b
        guard total.isFinite else { throw RandomGenerationError.unsupportedMagnitude }
        if total == 0 { return uniform() }
        let mode = a / total
        // 對數密度的二階導數不大於 −(a+b)，故以眾數為中心的二次式給出上界。
        for _ in 0..<limit {
            let x = normalProposal
                ? try truncatedNormal(mean: mode, standardDeviation: 1 / sqrt(total),
                                      lower: 0, upper: 1, maxAttempts: limit)
                : uniform()
            let delta = x - mode
            let difference: Double
            if a == 0 {
                difference = b * log1p(-x)
            } else if b == 0 {
                difference = a * log(x)
            } else if abs(delta) < 0.5 * min(mode, 1 - mode) {
                difference = -a * RandomMath.logResidual(delta / mode)
                    - b * RandomMath.logResidual(-delta / (1 - mode))
            } else {
                difference = a * (log(x) - log(mode)) + b * (log1p(-x) - log(b / total))
            }
            let correction = normalProposal ? 0.5 * total * delta * delta : 0
            if log(uniform()) <= difference + correction { return x }
        }
        throw RandomGenerationError.attemptLimitExceeded(limit)
    }

    /// 附錄 A.8。先減去最大的 Gamma 對數值，避免所有分量同時下溢。
    public mutating func dirichlet(concentrations: [Double], maxAttempts: Int = 100_000) throws -> [Double] {
        guard !concentrations.isEmpty, concentrations.allSatisfy({ $0 > 0 && $0.isFinite }) else {
            throw RandomGenerationError.invalidShape
        }
        try RandomMath.checkAttempts(maxAttempts)
        if concentrations.count == 1 { return [1] }
        let logs = try concentrations.map { try logUnitGamma($0, maxAttempts: maxAttempts) }
        guard let largest = logs.max(), largest.isFinite else { throw SimulationError.numericalOverflow }
        let scaled = logs.map { exp($0 - largest) }
        let sum = compensatedSum(scaled)
        return scaled.map { $0 / sum }
    }
}
