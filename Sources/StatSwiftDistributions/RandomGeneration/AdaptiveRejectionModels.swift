import Foundation

extension AdaptiveRejectionSampler {
    /// 例 2.25。給定母體大小，從捕捉機率的對數勝算後驗抽樣。
    public static func captureLogOdds(
        population: Int, captures: Int, priorMean: Double = 0, priorStandardDeviation: Double = 1,
        initialPoints: [Double]
    ) throws -> Self {
        guard population > 0, (0...population).contains(captures) else {
            throw RandomGenerationError.invalidPopulation
        }
        try RandomMath.checkLocationScale(priorMean, priorStandardDeviation)
        return try Self(initialPoints: initialPoints) { x in
            let z = (x - priorMean) / priorStandardDeviation
            let linear = x < 0 ? Double(captures) * x : -Double(population - captures) * x
            return linear - Double(population) * log1p(exp(-abs(x))) - 0.5 * z * z
        }
    }

    /// 例 2.26、習題 2.38。log λᵢ = offsetᵢ + predictorᵢ × θ。
    /// 抽截距時 predictor 全填 1。抽斜率時把固定的截距放入 offset。
    public static func poissonRegressionCoefficient(
        counts: [Int], predictor: [Double], offset: [Double],
        priorMean: Double = 0, priorStandardDeviation: Double = 1, initialPoints: [Double]
    ) throws -> Self {
        guard !counts.isEmpty, counts.count == predictor.count, counts.count == offset.count else {
            throw RandomGenerationError.invalidDimension
        }
        guard counts.allSatisfy({ $0 >= 0 }) else { throw SimulationError.invalidTrialCount }
        for i in counts.indices where !predictor[i].isFinite || !offset[i].isFinite {
            throw SimulationError.nonFiniteObservation(index: i)
        }
        try RandomMath.checkLocationScale(priorMean, priorStandardDeviation)
        return try Self(initialPoints: initialPoints) { x in
            let z = (x - priorMean) / priorStandardDeviation
            var value = -0.5 * z * z
            for i in counts.indices {
                let eta = offset[i].addingProduct(predictor[i], x)
                let rate = exp(eta)
                if !rate.isFinite { return -.infinity }
                value += Double(counts[i]) * eta - rate
            }
            return value
        }
    }

    /// 習題 2.40(d) 的推廣。原密度正比於 x^power exp(−linear × x − reciprocal / x)。
    /// 回傳的抽樣器產生 log(x)，密度已包含變數變換的雅可比項。
    public static func logGeneralizedInverseGaussian(
        power: Double, linear: Double, reciprocal: Double, initialPoints: [Double]? = nil
    ) throws -> Self {
        guard power.isFinite else { throw RandomGenerationError.invalidShape }
        try RandomMath.checkRate(linear)
        try RandomMath.checkRate(reciprocal)
        let a = log(linear), b = log(reciprocal)
        let p = power + 1
        let points: [Double]
        if let initialPoints {
            points = initialPoints
        } else {
            // 對數尺度的眾數滿足 linear × exp(y) − reciprocal × exp(−y) = power + 1。
            let curvature = hypot(p, 2 * exp((a + b) / 2))
            guard curvature.isFinite, curvature > 0 else { throw RandomGenerationError.unsupportedMagnitude }
            let major = log(curvature / 2 + abs(p) / 2)
            let mode = p >= 0 ? major - a : b - major
            let step = min(1, 2 / sqrt(curvature))
            points = [mode - step, mode, mode + step]
        }
        return try Self(initialPoints: points) { y in
            p * y - exp(a + y) - exp(b - y)
        }
    }

    /// 習題 2.41(d)。給定各組潛在速率 θᵢ，抽取共用速率 log(β) 的完整條件分布。
    public static func logGammaRate(
        latentRates: [Double], shape: Double, priorShape: Double = 0.1, priorRate: Double = 1
    ) throws -> Self {
        guard !latentRates.isEmpty else { throw SimulationError.emptySample }
        try RandomMath.checkShape(shape)
        try RandomMath.checkShape(priorShape)
        try RandomMath.checkRate(priorRate)
        for rate in latentRates { try RandomMath.checkRate(rate) }
        let a = try RandomMath.positive(priorShape + shape * Double(latentRates.count))
        let b = try RandomMath.positive(priorRate + compensatedSum(latentRates))
        let mode = log(a) - log(b), step = min(1, 2 / sqrt(a))
        return try Self(initialPoints: [mode - step, mode, mode + step]) { y in
            let delta = y - mode
            return a * (delta - expm1(delta))
        }
    }
}

extension SimulationRNG {
    /// 例 2.25。回傳機率，參數在對數勝算尺度。
    public mutating func logitNormal(mean: Double, standardDeviation: Double) throws -> Double {
        try RandomMath.logistic(normal(mean: mean, standardDeviation: standardDeviation))
    }

    /// 廣義逆高斯原尺度樣本。固定參數重複抽樣時，可沿用 logGeneralizedInverseGaussian 建立的抽樣器。
    public mutating func generalizedInverseGaussian(
        power: Double, linear: Double, reciprocal: Double, maxAttempts: Int = 100_000
    ) throws -> Double {
        var sampler = try AdaptiveRejectionSampler.logGeneralizedInverseGaussian(
            power: power, linear: linear, reciprocal: reciprocal
        )
        return try RandomMath.positive(exp(sampler.sample(using: &self, maxAttempts: maxAttempts)))
    }
}
