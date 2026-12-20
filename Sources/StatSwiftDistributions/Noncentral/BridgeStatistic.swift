import Foundation

/// 連續、事先指定的虛無分配下，經驗分配函數之布朗橋極限。
enum BridgeStatistic: ContinuousLaw {
    case cramerVonMises, andersonDarling, kuiper, watson

    /// 在兩種級數均快速收斂處切換，讓尾端直接保留主指數。
    private var threshold: Double {
        switch self {
        case .cramerVonMises: 0.125
        case .andersonDarling: 1
        case .kuiper: 1.2
        case .watson: 0.08
        }
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        guard x.isFinite, x > 0 else { return -.infinity }
        return try logValue(x, density: true)
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= 0 { return .below }
        if x == .infinity { return .above }
        return try .fromLog(logValue(x, density: false), upper: x > threshold)
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        try StatisticQuantile.solve(p, upperTail, start: log(threshold), tails: tails(at:))
    }

    func moments() throws -> DistributionMoments {
        switch self {
        case .cramerVonMises: return try .init(1.0 / 6, 1.0 / 45)
        case .andersonDarling: return try .init(1, 2 * .pi * .pi / 3 - 6)
        case .kuiper: return try .init(sqrt(.pi / 2), .pi * .pi / 6 - .pi / 2)
        case .watson: return try .init(1.0 / 12, 1.0 / 360)
        }
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        try quantile(rng.uniform())
    }

    private func logValue(_ x: Double, density: Bool) throws -> Double {
        switch self {
        case .kuiper, .watson: return try circular(x, density)
        case .cramerVonMises, .andersonDarling:
            return try x > threshold ? quadraticUpper(x, density) : quadraticLower(x, density)
        }
    }

    private func logSeries(_ term: (Int) throws -> Double) throws -> Double {
        var sum = CompensatedSum()
        for i in 0..<64 {
            let value = try term(i)
            sum.add(value)
            // 切換點的選取使得首項之後，各項絕對值至少以幾何速度遞減。
            if i > 0 && abs(value) < 1e-17 * sum.value { return log(sum.value) }
        }
        throw ProbabilityError.didNotConverge("布朗橋極限分配級數")
    }

    /// Jacobi θ 函數變換。小 x 用倒數尺度，大 x 用原尺度的存活函數。
    private func circular(_ x: Double, _ density: Bool) throws -> Double {
        let kuiper = self == .kuiper
        let upper = x > threshold
        let lead: Double
        if upper { lead = kuiper ? 2 * x * x : 2 * .pi * .pi * x }
        else { lead = kuiper ? (0.5 * .pi * .pi / x) / x : 0.125 / x }
        guard lead.isFinite else { return -.infinity }
        let logFactor: Double
        if kuiper {
            if upper {
                logFactor = log(lead) + (density ? log(16.0) + log(x) : log(4.0))
            } else {
                let base = ProbabilityMath.halfLogTwoPi + 2 * log(Double.pi) - 3 * log(x)
                logFactor = base + (density ? log(2.0) + log(lead) - log(x) : 0)
            }
        } else {
            if upper {
                logFactor = density ? log(4 * Double.pi * Double.pi) : log(2.0)
            } else {
                let base = 0.5 * (log(2 / Double.pi) - log(x))
                logFactor = base + (density ? log(lead) - log(x) : 0)
            }
        }
        let sum = try logSeries { i in
            let j = Double(!kuiper && !upper ? 2 * i + 1 : i + 1)
            let square = j * j, weight = exp(-lead * (square - 1))
            if kuiper {
                if density { return weight * square * (square - 1.5 / lead) }
                return weight * (upper ? square - 0.5 / lead : square)
            }
            if upper { return (i.isMultiple(of: 2) ? weight : -weight) * (density ? square : 1) }
            return weight * (density ? square - 0.5 / lead : 1)
        }
        return logFactor + sum - lead
    }

    /// 展開雙曲函數的平方根倒數，再對每項作拉普拉斯反演。
    /// 各項包含 exp(−A)，A 為首項指數乘上 (4j+1)²。密度在積分內直接微分。
    private func quadraticLower(_ x: Double, _ density: Bool) throws -> Double {
        let ad = self == .andersonDarling
        let lead = (ad ? .pi * .pi / 8 : 0.125) / x
        guard lead.isFinite else { return -.infinity }
        let factor = ad
            ? log(4.0) - 0.5 * (log(Double.pi) + log(x))
            : log(8 * sqrt(2 / Double.pi)) - DistributionFunctions.logGammaPositive(0.25)
        var coefficient = 1.0, remaining = 8_192
        let sum = try logSeries { j in
            if j > 0 { coefficient *= (ad ? -1 : 1) * (1 - 0.5 / Double(j)) }
            let m = Double(4 * j + 1)
            let weight = exp(-lead * (m * m - 1))
            if weight == 0 { return 0 }
            let a = lead * (m * m)
            // 兩個核分別按 exp(−y²) 與 exp(−y⁴) 衰減，積分上限後的誤差小於 10⁻⁴³。
            let value = try StatisticIntegral.integrate(0, ad ? 10 : 4, tolerance: 2e-13, remaining: &remaining) { y in
                let z = y * y
                if ad {
                    let ratio = 1 + z / a
                    let kernel = exp(-z + (x / 8) / ratio)
                    return density ? kernel * (1 - (0.5 - x / 8 / (ratio * ratio)) / a) : kernel
                }
                let z4 = z * z
                let kernel = exp(-z4 - 0.75 * log1p(z4 / a))
                return density ? kernel * (1 - 0.75 * (z4 / a) / (a + z4)) : kernel
            }
            return coefficient * weight * value * (density ? m * m : 1) / (ad ? 1 : sqrt(m))
        }
        return factor + sum - lead + (density ? log(lead) - log(x) : 0)
    }

    /// 將反演路徑移至負實軸的分支切線。只需積分第 1 至 2、3 至 4、… 個分支點間的區段。
    /// 令 u = sin² θ 消去端點平方根奇異性，再將首項的指數和積分寬度提出。
    private func quadraticUpper(_ x: Double, _ density: Bool) throws -> Double {
        let ad = self == .andersonDarling
        let firstRate = ad ? 1 : Double.pi * Double.pi / 2
        let lead = x * firstRate
        guard lead.isFinite else { return -.infinity }
        let scale = sqrt(max(1, x))
        var remaining = 8_192
        let sum = try logSeries { j in
            let m = Double(2 * j + 1)
            let rate = ad ? m * (m + 1) / 2 : m * m * firstRate
            let weight = exp(-x * (rate - firstRate))
            if weight == 0 { return 0 }
            // t ≥ 16 時，sin θ ≥ 2θ/π 保證額外指數衰減至少為 exp(−6t²/π²)。
            let end = min(16, scale * .pi / 2)
            let value = try StatisticIntegral.integrate(0, end, tolerance: 2e-13, remaining: &remaining) { t in
                let theta = t / scale, sine = sin(theta), cosine = cos(theta)
                let u = sine * sine, v = cosine * cosine, w = m + u
                let z = Double.pi * min(u, v)
                let sinc = z < 1e-8 ? 1 : sin(z) / z
                let smooth = sqrt(max(u, v) / sinc)
                let change: Double, distance: Double, localRate: Double
                if ad {
                    change = 2 * (w + 0.5) * sqrt(w * (w + 1)) / .pi
                    distance = (x * u) * (m + 0.5 + 0.5 * u)
                    localRate = w * (w + 1) / 2
                } else {
                    change = 2 * .pi * w * sqrt(w)
                    distance = (x * u) * .pi * .pi * (m + 0.5 * u)
                    localRate = w * w * firstRate
                }
                return change * smooth * exp(-distance) / (density ? 1 : localRate)
            }
            return (j.isMultiple(of: 2) ? weight : -weight) * value
        }
        return sum - log(scale) - lead
    }
}
