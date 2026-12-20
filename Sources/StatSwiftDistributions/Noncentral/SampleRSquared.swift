import Foundation

/// 對常態預測變數的平方和取期望後，條件非中央貝他的卜瓦松權重成為負二項權重。
struct SampleRSquared: ContinuousLaw {
    let a, b, rho2: Double

    init(_ sampleSize: Int, _ predictors: Int, _ rho2: Double) throws {
        guard sampleSize >= 3, predictors >= 1, predictors <= sampleSize - 2 else {
            throw ProbabilityError.invalidParameter("樣本數須至少比預測變數個數多二")
        }
        guard rho2 >= 0, rho2 < 1 else { throw ProbabilityError.invalidParameter("母體 R²") }
        self.rho2 = rho2
        a = Double(predictors) / 2
        b = Double(sampleSize - 1 - predictors) / 2
    }

    private func weights() throws -> NoncentralMixingWeights {
        try NoncentralMixingWeights(shape: a + b, failureProbability: rho2)
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x < 0 || x > 1 { return -.infinity }
        if x == 0 {
            if a != 1 { return a < 1 ? .infinity : -.infinity }
            return log(b) + (a + b) * log1p(-rho2)
        }
        if x == 1 {
            if b != 1 { return b < 1 ? .infinity : -.infinity }
            return log(a + (a + b) * rho2 / (1 - rho2))
        }
        let u = log(x), v = log1p(-x)
        let front = try weights().sum(bound: b) { j in
            let term = ProbabilityMath.betaFront(a + j, b, logX: u, logY: v)
            let growth = x * (1 + b / (a + j))
            return ((term, term), (growth, growth))
        }
        return front.0 - u - v
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= 0 { return .below }
        if x >= 1 { return .above }
        let u = log(x), v = log1p(-x)
        let (p, q) = try weights().sum(bound: 1) { j in
            let t = try ProbabilityMath.betaTails(a + j, b, logX: u, logY: v)
            return ((t.logLower, t.logUpper), (1, 1 + b / (a + j)))
        }
        return try .fromLog(min(p, q), upper: q < p)
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        try StatisticQuantile.solve(p, upperTail, upper: 1, tails: tails(at:))
    }

    func moments() throws -> DistributionMoments {
        let mix = try weights()
        let reverse = a + (a + b) * rho2 / (1 - rho2) > b
        func conditional(_ j: Double) -> Double { (reverse ? b : a + j) / (a + b + j) }
        let mean = try mix.expectation(bound: 1, conditional)
        let variance = try mix.expectation(bound: 1) { j in
            let d = conditional(j) - mean, total = a + b + j
            return ((a + j) / total) * (b / total) / (total + 1) + d * d
        }
        return try .init(reverse ? 1 - mean : mean, variance)
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        let value = try sampleCorrelationProjection(a, b, sqrt(rho2), &rng)
        return value * value
    }
}

/// 將預測變數空間的第一軸對齊母體迴歸方向，以相互獨立的卡方與常態抽取投影和殘差。
func sampleCorrelationProjection(
    _ a: Double, _ b: Double, _ rho: Double, _ rng: inout SimulationRNG
) throws -> Double {
    let length = sqrt(try rng.chiSquared(degreesOfFreedom: 2 * (a + b)))
    let sigma = sqrt((1 - rho) * (1 + rho))
    let first = (rho * length).addingProduct(sigma, rng.standardNormal())
    let extra = a == 0.5 ? 0 : try rng.chiSquared(degreesOfFreedom: 2 * a - 1)
    let residual = try rng.chiSquared(degreesOfFreedom: 2 * b)
    let projection = a == 0.5 ? first : hypot(first, sigma * sqrt(extra))
    return try RandomMath.finite(projection / hypot(projection, sigma * sqrt(residual)))
}
