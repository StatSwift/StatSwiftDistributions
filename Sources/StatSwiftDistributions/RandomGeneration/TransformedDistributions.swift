import Foundation

public enum UniformOrderMethod: Sendable {
    case sorting
    case exponentialSpacings
}

extension SimulationRNG {
    /// 附錄 A.1，兩個參數皆在對數尺度。
    public mutating func logNormal(logMean: Double, logStandardDeviation: Double) throws -> Double {
        try RandomMath.positive(exp(normal(mean: logMean, standardDeviation: logStandardDeviation)))
    }

    public mutating func logistic(location: Double = 0, scale: Double = 1) throws -> Double {
        try RandomMath.checkLocationScale(location, scale)
        let u = uniform()
        return try RandomMath.finite(location.addingProduct(scale, log(u) - log1p(-u)))
    }

    /// 雙指數分布，標準差為 √2 倍的尺度。
    public mutating func laplace(location: Double = 0, scale: Double = 1) throws -> Double {
        try RandomMath.checkLocationScale(location, scale)
        let u = uniform()
        let z = u < 0.5 ? log(2 * u) : -log(2 * (1 - u))
        return try RandomMath.finite(location.addingProduct(scale, z))
    }

    public mutating func cauchy(location: Double = 0, scale: Double = 1) throws -> Double {
        try RandomMath.checkLocationScale(location, scale)
        let u = uniform()
        // 靠近兩端時改用餘切，避免在 ±π/2 附近損失有效位數。
        let z: Double
        if u < 0.25 { z = -1 / tan(.pi * u) }
        else if u > 0.75 { z = 1 / tan(.pi * (1 - u)) }
        else { z = tan(.pi * (u - 0.5)) }
        return try RandomMath.finite(location.addingProduct(scale, z))
    }

    /// 習題 2.26 的參數化，存活函數為 exp(−rate × x^shape)。
    public mutating func weibull(shape: Double, rate: Double = 1) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkRate(rate)
        return try RandomMath.positive(exp((log(-log(uniform())) - log(rate)) / shape))
    }

    /// 先抽 Γ(2, rate)，再以均勻亂數縮小，最後取 1/shape 次方。
    public mutating func weibullByMixture(shape: Double, rate: Double = 1) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkRate(rate)
        let sum = -log(uniform()) - log(uniform())
        return try RandomMath.positive(exp((log(sum) + log(uniform()) - log(rate)) / shape))
    }

    /// 附錄 A.9，第一型 Pareto。
    public mutating func pareto(shape: Double, minimum: Double) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkLocationScale(0, minimum)
        let delta = -log(uniform()) / shape
        let x = delta < 700 ? minimum * exp(delta) : exp(log(minimum) + delta)
        return try RandomMath.positive(max(minimum, x))
    }

    /// 最大值型極值分布。
    public mutating func gumbel(location: Double = 0, scale: Double = 1) throws -> Double {
        try RandomMath.checkLocationScale(location, scale)
        return try RandomMath.finite(location.addingProduct(-scale, log(-log(uniform()))))
    }

    public mutating func arcsine() -> Double {
        let x = sin(.pi / 2 * uniform())
        return x * x
    }

    /// 習題 2.21 的 Burr 分布，累積分布函數為 x^shape / (coefficient + x^shape)。
    public mutating func burr(shape: Double, coefficient: Double) throws -> Double {
        try RandomMath.checkShape(shape)
        try RandomMath.checkLocationScale(0, coefficient)
        let u = uniform()
        return try RandomMath.positive(exp((log(coefficient) + log(u) - log1p(-u)) / shape))
    }

    /// 例 2.11 及習題 2.17。n 個次序統計量須以 n + 1 個指數間距正規化。
    public mutating func uniformOrderStatistics(
        count: Int, method: UniformOrderMethod = .exponentialSpacings
    ) throws -> [Double] {
        guard count > 0, count <= Int.max / MemoryLayout<Double>.stride else {
            throw SimulationError.invalidSampleCount
        }
        switch method {
        case .sorting:
            return (0..<count).map { _ in uniform() }.sorted()
        case .exponentialSpacings:
            var total = 0.0
            var sums = [Double]()
            sums.reserveCapacity(count)
            for _ in 0..<count {
                total -= log(uniform())
                sums.append(total)
            }
            total -= log(uniform())
            for i in sums.indices { sums[i] = min(1.nextDown, sums[i] / total) }
            return sums
        }
    }

    /// 將相鄰均勻次序統計量的間距合併成整數參數的 Dirichlet 向量。
    public mutating func dirichletBySpacings(counts: [Int]) throws -> [Double] {
        guard !counts.isEmpty, counts.allSatisfy({ $0 > 0 }) else { throw RandomGenerationError.invalidShape }
        let total = try counts.reduce(0) { sum, count in
            guard sum <= Int.max - count else { throw SimulationError.invalidSampleCount }
            return sum + count
        }
        if counts.count == 1 { return [1] }
        let values = try uniformOrderStatistics(count: total - 1, method: .sorting)
        var index = 0, last = 0.0
        return counts.map { n in
            index += n
            let end = index == total ? 1 : values[index - 1]
            defer { last = end }
            return end - last
        }
    }
}
