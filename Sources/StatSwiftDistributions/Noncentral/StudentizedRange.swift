import Foundation

struct StudentizedRange: ContinuousLaw {
    let groups: Int
    let df: Double

    init(_ groups: Int, _ df: Double) throws {
        guard groups >= 2 else { throw ProbabilityError.invalidParameter("學生化全距至少需兩組") }
        guard df / 2 > 0 else { throw ProbabilityError.invalidParameter("學生化全距的自由度") }
        self.groups = groups
        self.df = df
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x < 0 || !x.isFinite { return -.infinity }
        if groups == 2 {
            let base = df.isInfinite ? ContinuousDistribution.normal() : .studentT(degreesOfFreedom: df)
            return try base.logDensity(at: x / sqrt(2)) + 0.5 * log(2.0)
        }
        if x == 0 { return -.infinity }
        return try NormalRange(groups).integral(log(x), df, .density)
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= 0 { return .below }
        if x == .infinity { return .above }
        if groups == 2 {
            // Q = √2 |T|。分開計算極靠近零的下尾。
            if df.isInfinite {
                if x < 1e-8 { return try .fromLog(log(x) - 0.5 * log(Double.pi)) }
                if x < 1 { return try .fromLog(log(erf(x / 2))) }
                return try .fromLog(ProbabilityMath.normalTails(x / sqrt(2)).logUpper + log(2.0), upper: true)
            }
            let odds = 2 * log(x) - log(2.0) - log(df)
            return try ProbabilityMath.betaTails(
                0.5, df / 2, logX: -ProbabilityMath.softplus(-odds), logY: -ProbabilityMath.softplus(odds)
            )
        }
        let range = try NormalRange(groups)
        var upper = x >= range.location
        var value = try range.integral(log(x), df, upper ? .upper : .lower)
        if value > log(0.75) {
            upper.toggle()
            value = try range.integral(log(x), df, upper ? .upper : .lower)
        }
        return try .fromLog(value, upper: upper)
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        try StatisticQuantile.solve(p, upperTail, start: log(3.0), tails: tails(at:))
    }

    func moments() throws -> DistributionMoments {
        guard df > 1 else { return try .init(nil, nil) }
        let range = try NormalRange(groups)
        let mean = try range.moment(1)
        let variance = try range.moment(2) - mean * mean
        if df.isInfinite { return try .init(mean, variance) }
        return try StudentScale(df).moments(numeratorMean: mean, numeratorVariance: variance)
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        let range: Double
        if groups <= 64 {
            var low = rng.standardNormal(), high = low
            for _ in 1..<groups {
                let z = rng.standardNormal()
                low = min(low, z)
                high = max(high, z)
            }
            range = high - low
        } else {
            // 先抽 k 個均勻變數的最小值，再抽其餘 k−1 個條件均勻變數的最大值。
            let logWidth = log(rng.uniform()) / Double(groups)
            let lower = -expm1(logWidth)
            let upper = -exp(logWidth) * expm1(log(rng.uniform()) / Double(groups - 1))
            let normal = ContinuousDistribution.normal()
            range = try normal.quantile(upper, upperTail: true) - normal.quantile(lower)
        }
        let scale = df.isInfinite ? 1 : try rng.studentScale(df, scale: 1)
        return try RandomMath.positive(range * scale)
    }
}

private struct NormalRange {
    enum Target { case density, lower, upper }
    let k: Double
    let location: Double

    init(_ groups: Int) throws {
        k = Double(groups)
        // 僅用來決定積分起點與優先計算的尾端。
        location = try 2 * ContinuousDistribution.normal().quantile(0.625 / (k + 0.25), upperTail: true)
    }

    func moment(_ order: Double) throws -> Double {
        if k == 2 { return order == 1 ? 2 / sqrt(.pi) : 2 }
        if k == 3 { return order == 1 ? 3 / sqrt(.pi) : 2 + 3 * sqrt(3) / .pi }
        let value = try StatisticIntegral.logIntegral(center: log(location), width: 1 / location, tolerance: 3e-12) { u in
            try density(u) + (order + 1) * u
        }
        return exp(value)
    }

    /// 在 log S 上混合常態全距。密度須另外乘上條件尺度 S。
    func integral(_ logX: Double, _ df: Double, _ target: Target) throws -> Double {
        if df.isInfinite { return try conditional(logX, target) }
        let scale = StudentScale(df)
        let center = peak(logX, df, target)
        return try StatisticIntegral.logIntegral(center: center, width: 1 / sqrt(max(1, df)), tolerance: 3e-12) { u in
            let weight = scale.logWeight(u)
            if weight == -.infinity { return weight }
            return try weight + (target == .density ? u : 0) + conditional(logX + u, target)
        }
    }

    /// 以區間中心在零的常態機率定位峰值。右尾採兩組差的尺度，並考慮組數。
    private func peak(_ logX: Double, _ df: Double, _ target: Target) -> Double {
        let adjustment = -0.5 * ProbabilityMath.softplus(2 * logX - log(2.0) - log(df))
        if target == .upper { return max(adjustment, min(0, log(location) - logX)) }
        let density = target == .density
        var l = density ? adjustment : 0
        var r = l + 0.5 * log1p((k - 1) / df)
        for _ in 0..<60 {
            let u = (l + r) / 2
            let w = exp(logX + u)
            let shape = curvature(w)
            let slope = -df * expm1(2 * u) + (density ? 1 - 0.5 * w * w + (k - 2) * shape : (k - 1) * shape)
            if slope > 0 { l = u } else { r = u }
        }
        return (l + r) / 2
    }

    /// w φ(w/2) / P(|Z| ≤ w/2)。
    private func curvature(_ w: Double) -> Double {
        if w < 1e-7 { return 1 }
        if w > 80 { return 0 }
        return w * exp(-0.125 * w * w - ProbabilityMath.halfLogTwoPi) / erf(w / sqrt(8))
    }

    /// 寬度極小時直接展開常態密度的積分，避免相近的兩個常態尾機率相減。
    private func gap(_ midpoint: Double, _ w: Double, _ logW: Double) throws -> Double {
        let z = abs(midpoint)
        if w * (1 + z) < 0.002 {
            let zz = z * z, ww = w * w
            let term = (zz - 1) / 24 + ww * (zz * zz - 6 * zz + 3) / 1_920
            return logW - 0.5 * zz - ProbabilityMath.halfLogTwoPi + log1p(ww * term)
        }
        let first = try ProbabilityMath.normalTails(z - w / 2).logUpper
        let last = try ProbabilityMath.normalTails(z + w / 2).logUpper
        return first + RandomMath.logComplement(last - first)
    }

    /// 以最小值 z 為條件。上尾直接對「其餘至少一個超過 z+w」積分。
    private func conditional(_ logW: Double, _ target: Target) throws -> Double {
        if target == .density { return try density(logW) }
        let w = exp(logW), upper = target == .upper
        let logK = log(k), logOthers = log(k - 1)
        // 上界分別來自任兩組之差的聯集、常態密度的最大值。
        if !upper && logK + logOthers - 0.25 * w * w < -40 { return 0 }
        if upper && logK + (k - 1) * (logW - ProbabilityMath.halfLogTwoPi) < -40 { return 0 }
        // 任兩個標準化差值的相關係數至多為 1/2。Bonferroni 不等式給出
        // 聯集中兩兩交集總和相對於單項總和的上界 k(k−1) exp(−w²/12)/2。
        if upper && (w / 12) * w > 40 + logK + logOthers {
            return try logK + logOthers + ProbabilityMath.normalTails(w / sqrt(2)).logUpper
        }
        let center = -0.5 * (upper ? max(w, location) : min(w, location))
        let width = !upper && w < location ? 1 / sqrt(1 + (k - 1) * curvature(w)) : min(1, 2 / location)
        let integral = try StatisticIntegral.logIntegral(center: center, width: width, tolerance: 8e-13) { z in
            let front = -0.5 * z * z - ProbabilityMath.halfLogTwoPi
            if !upper { return try front + (k - 1) * gap(z + w / 2, w, logW) }
            let first = try ProbabilityMath.normalTails(z).logUpper
            let ratio = try min(0, ProbabilityMath.normalTails(z + w).logUpper - first)
            let exceed = ratio + logOthers < -40
                ? ratio + logOthers
                : RandomMath.logComplement((k - 1) * RandomMath.logComplement(ratio))
            return front + (k - 1) * first + exceed
        }
        return logK + integral
    }

    /// 最小值與最大值的中點為 t，兩端密度的乘積是 exp(−t²−w²/4)/(2π)。
    private func density(_ logW: Double) throws -> Double {
        let w = exp(logW)
        let factor = 0.25 * w * w
        if !factor.isFinite { return -.infinity }
        if k == 3 {
            let area = w < 1e-8 ? logW - 0.5 * log(3 * Double.pi) : log(erf(w / sqrt(12)))
            return log(3.0) - 0.5 * log(Double.pi) - factor + area
        }
        let width = 1 / sqrt(2 + (k - 2) * curvature(w))
        let integral = try StatisticIntegral.logIntegral(
            center: 0, width: width, tolerance: 8e-13, domain: .symmetric
        ) { t in
            try -t * t + (k - 2) * gap(t, w, logW)
        }
        return log(k) + log(k - 1) - log(2 * Double.pi) - factor + integral
    }
}
