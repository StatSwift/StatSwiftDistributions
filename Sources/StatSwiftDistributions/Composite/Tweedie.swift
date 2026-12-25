import Foundation

/// 冪次 1 < p < 2 的 Tweedie 分配，在 0 有原子，正值部分連續。
///
/// 次數 N 服從平均 λ 的卜瓦松，給定 N = n > 0 時總和服從形狀 nα、尺度 θ 的伽瑪。
/// λ = μ²⁻ᵖ/(φ(2−p))、α = (2−p)/(p−1)、θ = φ(p−1)μᵖ⁻¹，平均為 μ，變異數為 φμᵖ。
public struct TweedieDistribution: MixedLaw, Equatable {
    public let mean: Double
    public let dispersion: Double
    public let power: Double
    /// 卜瓦松次數的平均 λ。P(X = 0) = exp(−λ)。
    public let rate: Double
    /// 單次金額的伽瑪形狀 α 與尺度 θ。
    public let severityShape: Double
    public let severityScale: Double

    public init(mean: Double, dispersion: Double, power: Double) throws {
        try ProbabilityMath.positive(mean, dispersion)
        guard power > 1, power < 2 else {
            throw ProbabilityError.invalidParameter(
                "Tweedie 冪次須大於 1 且小於 2。冪次為 1、2、3 時請改用卜瓦松、伽瑪、逆高斯分配"
            )
        }
        self.mean = mean
        self.dispersion = dispersion
        self.power = power
        rate = exp((2 - power) * log(mean) - log(dispersion)) / (2 - power)
        severityShape = (2 - power) / (power - 1)
        severityScale = exp((power - 1) * log(mean) + log(dispersion)) * (power - 1)
        guard rate > 0, rate.isFinite, severityScale > 0, severityScale.isFinite,
              severityShape > 0, severityShape.isFinite else {
            throw ProbabilityError.numerical("Tweedie 的次數或金額參數")
        }
    }

    public func logProbability(of x: Double) throws -> Double {
        try CompositeProbability.check(x)
        return x == 0 ? -rate : -.infinity
    }

    public func logProbability(after lower: Double, through upper: Double) throws -> Double {
        guard lower <= upper else { throw ProbabilityError.invalidObservation("區間界限") }
        if lower == upper || upper < 0 { return -.infinity }
        // 原子在區間內時，整段都是下尾。
        if lower < 0 { return try tails(at: upper).logLower }
        let a = try tails(at: lower), b = try tails(at: upper)
        return try CompositeProbability.interval(a, b) {
            // 兩端機率過近時直接對密度積分。靠近原點而且兩端倍數差距大時，密度可能陡升，改逐項計算。
            if upper <= 2 * lower {
                let peak = try logDensity(at: lower + (upper - lower) / 2)
                return try peak + log(PositiveQuadrature.integrate(0, 1) { u in
                    exp(try logDensity(at: lower + (upper - lower) * u) - peak)
                }) + log(upper - lower)
            }
            let l = lower / severityScale, r = upper / severityScale
            return try mixture(near: densityMode(r)) { n in
                try ContinuousDistribution.gamma(shape: n * severityShape, rate: 1)
                    .logProbability(after: l, through: r)
            }
        }
    }

    /// 連續部分的密度，已乘上 1 − P(X = 0) 的權重。原點採單側極限。
    public func logDensity(at x: Double) throws -> Double {
        try CompositeProbability.check(x)
        if x < 0 || !x.isFinite { return -.infinity }
        if x == 0 {
            if severityShape != 1 { return severityShape < 1 ? .infinity : -.infinity }
            return log(rate) - rate - log(severityScale)
        }
        let z = x / severityScale, logZ = ProbabilityMath.logRatio(x, severityScale)
        if usesInversion(z) { return try CumulantInversion.logValue(cumulant, at: z, .density) - log(severityScale) }
        return try mixture(near: densityMode(z)) { n in
            ProbabilityMath.gammaFront(n * severityShape, z: z, logZ: logZ)
        } - log(x)
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        try CompositeProbability.check(x)
        if x < 0 { return .below }
        if x == .infinity { return .above }
        if x == 0 { return try .fromLog(-rate) }
        let z = x / severityScale, logZ = ProbabilityMath.logRatio(x, severityScale)
        let inverting = usesInversion(z)
        func tail(_ upper: Bool) throws -> Double {
            if inverting { return try min(0, CumulantInversion.logValue(cumulant, at: z, upper ? .upper : .lower)) }
            let value = try mixture(near: densityMode(z)) { n in
                let t = try ProbabilityMath.gammaTails(n * severityShape, z: z, logZ: logZ)
                return upper ? t.logUpper : t.logLower
            }
            return min(0, upper ? value : ProbabilityMath.logAdd(value, -rate))
        }
        var upper = x > mean
        var value = try tail(upper)
        if value > log(0.75) {
            upper.toggle()
            value = try tail(upper)
        }
        return try .fromLog(value, upper: upper)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try CompositeTarget(p, upperTail: upperTail).real(lower: 0, upper: .infinity, tails: tails(at:))
    }

    public func moments() throws -> DistributionMoments {
        try .init(mean, exp(log(dispersion) + power * log(mean)))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        let count = try rng.poisson(rate: rate)
        if count == 0 { return 0 }
        return try RandomMath.finite(severityScale * exp(rng.logUnitGamma(Double(count) * severityShape)))
    }

    private var cumulant: CompoundGammaCumulant { .init(rate: rate, shape: severityShape) }

    /// 次數很大時級數的項數過多，改為反演動差母函數。原子的機率此時可忽略。
    /// 單次金額接近常數（α 很大）而且次數不夠多時，分配仍有格點狀的起伏，保留級數。
    private func usesInversion(_ z: Double) -> Bool {
        let count = min(rate, densityMode(z))
        return count > 1_000 && count > 10 * severityShape
    }

    /// 使卜瓦松質量與伽瑪密度乘積最大的次數，約為 (λ (z/α)^α)^(1/(1+α))。
    private func densityMode(_ z: Double) -> Double {
        let a = severityShape
        return exp((log(rate) + a * (log(z) - log(a))) / (1 + a))
    }

    /// Σₙ P(N = n) exp(term(n))，n 從 1 起算。先找到最大項，再往兩側加總到可忽略為止。
    private func mixture(near start: Double, _ term: (Double) throws -> Double) throws -> Double {
        let logRate = log(rate)
        func value(_ n: Double) throws -> Double {
            try ProbabilityMath.gammaFront(n, z: rate, logZ: logRate) - log(n) + term(n)
        }
        // 超過 2⁵² 時相鄰整數已無法全部表示。
        guard start < 1e15, rate < 1e15 else { throw ProbabilityError.didNotConverge("Tweedie 的級數") }
        var peak = max(1, start.rounded()), height = try value(peak)
        let other = max(1, rate.rounded()), alternative = try value(other)
        if alternative > height { (peak, height) = (other, alternative) }
        var step = max(1, sqrt(peak).rounded())
        for _ in 0..<512 {
            let right = try value(peak + step)
            if right > height {
                (peak, height) = (peak + step, right)
                step *= 2
                continue
            }
            if peak - step >= 1 {
                let left = try value(peak - step)
                if left > height {
                    (peak, height) = (peak - step, left)
                    step *= 2
                    continue
                }
            }
            if step == 1 { break }
            step = (step / 2).rounded(.up) < step ? (step / 2).rounded(.up) : 1
        }
        guard height.isFinite else {
            if height == -.infinity { return height }
            throw ProbabilityError.numerical("Tweedie 級數的最大項")
        }

        var sum = CompensatedSum(1), terms = 0
        for direction in [1.0, -1.0] {
            var n = peak + direction, previous = 1.0
            while n >= 1 {
                let v = exp(try value(n) - height)
                sum.add(v)
                terms += 1
                if terms & 1023 == 0 { try Task.checkCancellation() }
                guard terms < 2_000_000 else { throw ProbabilityError.didNotConverge("Tweedie 的級數") }
                // 各項的對數為凹函數，其餘各項不超過公比為 v/previous 的等比級數。
                if v < previous && v * v / (previous - v) < 1e-17 * sum.value { break }
                previous = v
                n += direction
            }
        }
        return height + log(sum.value)
    }
}

/// 單次金額為尺度 1 的伽瑪時，K(s) = λ((1−s)^(−α) − 1)。
private struct CompoundGammaCumulant: CumulantFunction {
    let rate, shape: Double
    var domain: (lower: Double, upper: Double) { (-.infinity, 1) }

    func values(_ s: Double) -> (Double, Double, Double, Double) {
        let logR = log1p(-s), r = 1 - s
        let k1 = rate * shape * exp(-(shape + 1) * logR)
        let k2 = k1 * (shape + 1) / r
        return (rate * expm1(-shape * logR), k1, k2, k2 * (shape + 2) / r)
    }

    func increment(from c: Double, by d: ComplexValue) -> ComplexValue {
        let r = 1 - c
        let power = (-shape) * ((-1 / r) * d).logOnePlus
        // exp(power) − 1 的實部寫成兩個小量之和，避免與 1 相消。
        let half = sin(0.5 * power.im), grown = exp(power.re)
        let change = ComplexValue(re: expm1(power.re) - 2 * grown * half * half, im: grown * sin(power.im))
        return (rate * exp(-shape * log1p(-c))) * change
    }
}
