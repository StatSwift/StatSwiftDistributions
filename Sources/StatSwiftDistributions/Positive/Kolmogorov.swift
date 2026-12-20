import Foundation

/// 標準布朗橋絕對值的最大值。小 x 採 Jacobi 變換後的級數，大 x 直接累積交錯上尾。
struct PositiveKolmogorov: PositiveKernel {
    private func series(_ x: Double, density: Bool) throws -> Double {
        if x == 0 { return -.infinity }
        let left = x < 0.85
        let rate = left ? (Double.pi * .pi / 8) / x / x : 2 * x * x
        if !rate.isFinite { return -.infinity }
        // 先提出第一項，exp(−rate) 下溢時仍可保留對數值。密度逐項微分。
        let leading: Double
        if left {
            let logDerivative = PositiveMath.logTwo + log(rate) + log1p(-0.5 / rate) - log(x)
            leading = ProbabilityMath.halfLogTwoPi - log(x) - rate + (density ? logDerivative : 0)
        } else {
            leading = PositiveMath.logTwo - rate + (density ? log(4.0) + log(x) : 0)
        }
        var sum = CompensatedSum(1)
        for j in 1...32 {
            let k = Double(left ? 2 * j + 1 : j + 1)
            let sign = !left && j % 2 == 1 ? -1.0 : 1.0
            var term = sign * exp(-rate * (k * k - 1))
            if density { term *= left ? (k * k - 0.5 / rate) / (1 - 0.5 / rate) : k * k }
            sum.add(term)
            if abs(term) < Double.ulpOfOne * sum.value { return leading + log(sum.value) }
        }
        throw ProbabilityError.didNotConverge("Kolmogorov 極限分配級數")
    }

    func logPDF(_ x: Double) throws -> Double { try series(x, density: true) }

    func probabilities(_ x: Double) throws -> ProbabilityTails {
        try .fromLog(series(x, density: false), upper: x >= 0.85)
    }

    func moments() throws -> DistributionMoments {
        let m = sqrt(Double.pi / 2) * PositiveMath.logTwo
        return try .init(m, Double.pi * .pi / 12 - m * m)
    }
}
