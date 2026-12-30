import Foundation

extension EllipticalCopula {
    private func gaussianPairCorrelation() throws -> Double {
        guard dimension == 2, degreesOfFreedom == nil else {
            throw ProbabilityError.invalidParameter("離散與混合邊際限二元高斯 copula")
        }
        return correlation[0][1]
    }

    /// 由較小一尾的對數反解標準常態分位數。即使 exp(logP) 已下溢也不經過機率尺度。
    private static func normalScore(_ tails: ProbabilityTails) throws -> Double {
        if tails.logLower == tails.logUpper { return 0 }
        let sign = tails.logLower < tails.logUpper ? -1.0 : 1.0
        let target = min(tails.logLower, tails.logUpper)
        if target == -.infinity { return sign * .infinity }
        guard target.isFinite && target < 0 else { throw ProbabilityError.numerical("高斯 copula 邊際機率") }
        var a = 0.0, b = max(1, sqrt(-target) * sqrt(2.0))
        for _ in 0..<128 {
            let mid = a + (b - a) / 2
            if mid == a || mid == b { return sign * b }
            let lp = try ProbabilityMath.normalTails(mid).logUpper
            if lp == target { return sign * mid }
            if lp > target { a = mid } else { b = mid }
        }
        throw ProbabilityError.didNotConverge("高斯 copula 分位數")
    }

    private static func latentBand(_ k: Int, _ distribution: any IntegerLaw) throws -> GaussianBand {
        let lo = k == Int.min ? -Double.infinity : try normalScore(distribution.tails(at: k - 1))
        let hi = try normalScore(distribution.tails(at: k))
        guard lo < hi else { throw ProbabilityError.numerical("離散機率太小，常態閾值無法區分") }
        return GaussianBand(lo, hi)
    }

    /// 兩個整數邊際，以跳點前後的 CDF 建立潛在常態矩形。
    public func logProbability(of values: [Int], marginals: [any IntegerLaw]) throws -> Double {
        let r = try gaussianPairCorrelation()
        guard marginals.count == 2 else { throw ProbabilityError.invalidParameter("整數邊際個數") }
        guard values.count == 2 else { throw ProbabilityError.invalidObservation("整數座標個數") }
        let x = try marginals[0].logProbability(of: values[0])
        let y = try marginals[1].logProbability(of: values[1])
        if x == -.infinity || y == -.infinity { return -.infinity }
        if r == 0 || x == 0 || y == 0 { return x + y }
        let a = try Self.latentBand(values[0], marginals[0])
        let b = try Self.latentBand(values[1], marginals[1])
        return try BivariateNormalRectangle(
            lower: [a.a, b.a], upper: [a.b, b.b], correlation: r
        ).logProbability
    }

    /// 混合觀測的聯合對數密度，參考測度為勒貝格測度乘計數測度。
    public func logDensity(
        continuous x: Double, discrete k: Int,
        continuousMarginal: any ContinuousLaw, discreteMarginal: any IntegerLaw
    ) throws -> Double {
        let r = try gaussianPairCorrelation()
        guard x.isFinite else { throw ProbabilityError.invalidObservation("連續觀測須有限") }
        let logPDF = try continuousMarginal.logDensity(at: x)
        let logPMF = try discreteMarginal.logProbability(of: k)
        if logPDF == -.infinity || logPMF == -.infinity { return -.infinity }
        if r == 0 || logPMF == 0 { return logPDF + logPMF }
        let z = try Self.normalScore(continuousMarginal.tails(at: x))
        // 連續邊際支撐集的端點選擇零密度版本，與既有連續 copula 慣例一致。
        if !z.isFinite { return -.infinity }
        let band = try Self.latentBand(k, discreteMarginal)
        let logConditional = try band.logMass(given: z, rho: r, sd: sqrt((1 - r) * (1 + r)))
        if !logConditional.isFinite { throw ProbabilityError.numerical("條件整數機率") }
        return logPDF + logConditional
    }

    public func logLikelihood(
        _ observations: some Sequence<[Int]>, marginals: [any IntegerLaw]
    ) throws -> Double {
        _ = try gaussianPairCorrelation()
        guard marginals.count == 2 else { throw ProbabilityError.invalidParameter("整數邊際個數") }
        return try ProbabilityMath.likelihood(observations) { try logProbability(of: $0, marginals: marginals) }
    }

    public func logLikelihood(
        _ observations: some Sequence<(Double, Int)>,
        continuousMarginal: any ContinuousLaw, discreteMarginal: any IntegerLaw
    ) throws -> Double {
        _ = try gaussianPairCorrelation()
        return try ProbabilityMath.likelihood(observations) { pair in
            try logDensity(continuous: pair.0, discrete: pair.1,
                           continuousMarginal: continuousMarginal, discreteMarginal: discreteMarginal)
        }
    }
}
