import Foundation

/// 多個處理組與同一對照組比較時，各 t 統計量或其絕對值的最大值。
/// 第 i 個統計量為 (√(1−λᵢ²) Zᵢ + λᵢ Z₀) / S，Z 為獨立標準常態，S = √(V/ν) 為共用的獨立尺度。
struct DunnettMaximum: ContinuousLaw {
    let loadings: [Double]
    let df: Double
    let absolute: Bool
    private let normal: DunnettNormal

    init(_ loadings: [Double], _ df: Double, absolute: Bool) throws {
        guard !loadings.isEmpty else { throw ProbabilityError.invalidParameter("多對一比較至少需一個處理組") }
        guard loadings.allSatisfy({ abs($0) < 1 }) else {
            throw ProbabilityError.invalidParameter("多對一比較的 λ 須介於 −1 與 1")
        }
        guard df / 2 > 0 else { throw ProbabilityError.invalidParameter("多對一比較的自由度") }
        self.loadings = loadings
        self.df = df
        self.absolute = absolute
        normal = DunnettNormal(loadings, absolute: absolute)
    }

    /// 單一處理組就是 t 或常態分配。
    private var single: ContinuousDistribution? {
        guard loadings.count == 1 else { return nil }
        return df.isInfinite ? .normal() : .studentT(degreesOfFreedom: df)
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if !x.isFinite || (absolute && x < 0) { return -.infinity }
        if let single { return try single.logDensity(at: x) + (absolute ? log(2.0) : 0) }
        if absolute && x == 0 { return -.infinity }
        return try mixture(x, .density)
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if absolute && x <= 0 || x == -.infinity { return .below }
        if x == .infinity { return .above }
        if let single {
            if !absolute { return try single.tails(at: x) }
            // 小 x 的下尾是密度在對稱區間的面積，由 F 或誤差函數直接計算。
            if df.isInfinite {
                if x < 1 { return try .fromLog(ProbabilityMath.normalInterval(0, 2 * x, log(2 * x))) }
                return try .fromLog(ProbabilityMath.normalTails(x).logUpper + log(2.0), upper: true)
            }
            let odds = 2 * log(x) - log(df)
            return try ProbabilityMath.betaTails(
                0.5, df / 2,
                logX: -ProbabilityMath.softplus(-odds), logY: -ProbabilityMath.softplus(odds)
            )
        }
        var upper = x > 1
        var value = try min(0, mixture(x, upper ? .upper : .lower))
        if value > log(0.75) {
            upper.toggle()
            value = try min(0, mixture(x, upper ? .upper : .lower))
        }
        return try .fromLog(value, upper: upper)
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        if absolute {
            return try StatisticQuantile.solve(p, upperTail, start: log(2.0), tails: tails(at:))
        }
        return try StatisticQuantile.solve(p, upperTail, lower: -.infinity, start: 1, tails: tails(at:))
    }

    func moments() throws -> DistributionMoments {
        guard df > 1 else { return try .init(nil, nil) }
        let (mean, variance) = try normal.moments()
        if df.isInfinite { return try .init(mean, variance) }
        return try StudentScale(df).moments(numeratorMean: mean, numeratorVariance: variance)
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        let control = rng.standardNormal()
        var largest = -Double.infinity
        for loading in loadings {
            let own = rng.standardNormal() * sqrt((1 - loading) * (1 + loading))
            let z = own.addingProduct(loading, control)
            largest = max(largest, absolute ? abs(z) : z)
        }
        let scale = df.isInfinite ? 1 : try rng.studentScale(df, scale: 1)
        return try RandomMath.finite(largest * scale)
    }

    /// 在 log S 上混合常態情形。密度另乘條件尺度 S。
    private func mixture(_ x: Double, _ target: DunnettNormal.Target) throws -> Double {
        if df.isInfinite || (x == 0 && target != .density) {
            if x < -1e6 { throw ProbabilityError.numerical("多對一比較的極遠下尾") }
            return try normal.logValue(x, target)
        }
        let scale = StudentScale(df)
        func integrand(_ u: Double) throws -> Double {
            let weight = scale.logWeight(u)
            if weight == -.infinity { return weight }
            return try weight + (target == .density ? u : 0) + normal.logValue(x * exp(u), target)
        }
        // 觀測值極大時，質量集中在分母很小的區域。
        var start = 0.0
        if abs(x) > 3 {
            let shifted = log(3.0) - log(abs(x))
            if try integrand(shifted) > integrand(0) { start = shifted }
        }
        return try PeakIntegral.logIntegral(
            start: start, step: min(1, 1 / sqrt(df)), integrand
        )
    }
}

/// 分母固定為 1 的情形。給定共用的 Z₀ = z 後各統計量獨立。
private struct DunnettNormal: Sendable {
    enum Target { case density, lower, upper }

    private struct Group {
        let loading, spread, count: Double
    }

    private let groups: [Group]
    private let count: Double
    private let absolute: Bool
    /// 尾端的兩兩交集相對於單項的指數衰減率。
    private let separation: Double
    /// 條件機率對 z 的轉折寬度 √(1−λ²)/|λ| 的最小值。
    private let resolution: Double

    init(_ loadings: [Double], absolute: Bool) {
        // 雙尾時 λ 的正負號不影響分配。
        let values = (absolute ? loadings.map(abs) : loadings).sorted()
        var groups: [Group] = []
        for v in values {
            let n = groups.last?.loading == v ? groups.removeLast().count + 1 : 1
            groups.append(Group(loading: v, spread: sqrt((1 - v) * (1 + v)), count: n))
        }
        self.groups = groups
        self.absolute = absolute
        resolution = groups.map { $0.spread / max(abs($0.loading), $0.spread) }.min() ?? 1
        count = Double(loadings.count)
        let sizes = values.map(abs).sorted(by: >)
        let largest = sizes.count > 1 ? sizes[0] * sizes[1] : 0
        separation = 0.5 * (1 - largest) / (1 + largest)
    }

    func logValue(_ y: Double, _ target: Target) throws -> Double {
        if absolute && y <= 0 { return target == .upper ? 0 : -.infinity }
        // 所有統計量都低於極遠的 y。對數機率約小於 −10¹¹，混合積分可視為零。
        if y < -1e6 { return target == .upper ? 0 : -.infinity }
        if y > 1e100 { return target == .lower ? 0 : -.infinity }
        // 任兩個統計量同時超過 y 的機率不超過平均值超過 y 的機率，相對於單項為 exp(−separation y²)。
        if target != .lower && y > 0 && separation * y * y > 40 + log(count) {
            let single = try target == .density
                ? -0.5 * y * y - ProbabilityMath.halfLogTwoPi : ProbabilityMath.normalTails(y).logUpper
            return single + log(absolute ? 2 * count : count)
        }
        // 第 i 個統計量恰為 y 時，z 的條件分配以 λᵢy 為中心、√(1−λᵢ²) 為標準差。
        let centers = target == .lower ? [] : groups.map { $0.loading * y }
        return try PeakIntegral.logIntegral(
            start: 0, step: 1, centers: centers, resolution: resolution, symmetric: absolute
        ) { z in try conditional(y, z, target) - 0.5 * z * z - ProbabilityMath.halfLogTwoPi }
    }

    /// 給定 Z₀ = z 後的對數機率或密度。
    private func conditional(_ y: Double, _ z: Double, _ target: Target) throws -> Double {
        if target == .upper {
            var each = -Double.infinity, all = 0.0
            for g in groups {
                let upper = try exceed(g, y, z)
                each = ProbabilityMath.logAdd(each, log(g.count) + upper)
                all += g.count * RandomMath.logComplement(min(0, upper))
            }
            return each < -40 ? each : RandomMath.logComplement(all)
        }
        var all = 0.0
        var logs: [Double] = []
        for g in groups {
            let v = try within(g, y, z)
            all += g.count * v
            if target == .density { logs.append(v) }
        }
        if target == .lower { return all }
        var sum = -Double.infinity
        for (g, own) in zip(groups, logs) {
            let a = (y - g.loading * z) / g.spread
            var density = -0.5 * a * a
            if absolute {
                let b = (y + g.loading * z) / g.spread
                density = ProbabilityMath.logAdd(density, -0.5 * b * b)
            }
            sum = ProbabilityMath.logAdd(sum, density + log(g.count) - log(g.spread) + all - own)
        }
        return sum - ProbabilityMath.halfLogTwoPi
    }

    private func within(_ g: Group, _ y: Double, _ z: Double) throws -> Double {
        if absolute {
            let width = 2 * y / g.spread
            return try ProbabilityMath.normalInterval(g.loading * z / g.spread, width, log(width))
        }
        return try ProbabilityMath.normalTails((y - g.loading * z) / g.spread).logLower
    }

    private func exceed(_ g: Group, _ y: Double, _ z: Double) throws -> Double {
        let upper = try ProbabilityMath.normalTails((y - g.loading * z) / g.spread).logUpper
        if !absolute { return upper }
        return try ProbabilityMath.logAdd(upper, ProbabilityMath.normalTails((y + g.loading * z) / g.spread).logUpper)
    }

    func moments() throws -> (Double, Double) {
        /// 在 log|y| 上積分 |y|ʳ f(y)，正負兩側分開。
        func part(_ order: Double, _ sign: Double) throws -> Double {
            exp(try PeakIntegral.logIntegral(start: 0, step: 0.5) { v in
                try logValue(sign * exp(v), .density) + (order + 1) * v
            })
        }
        if count == 1 { return absolute ? (sqrt(2 / .pi), 1 - 2 / .pi) : (0, 1) }
        var mean = try part(1, 1), second = try part(2, 1)
        if !absolute {
            mean -= try part(1, -1)
            second += try part(2, -1)
        }
        return (mean, second - mean * mean)
    }
}
