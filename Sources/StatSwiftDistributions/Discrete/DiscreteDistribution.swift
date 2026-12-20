import Foundation

/// 常用整數分配。累積機率包含 k，上尾則為嚴格大於 k。
public enum DiscreteDistribution: IntegerLaw, Equatable {
    /// 首次成功前的失敗次數。
    case geometric(probability: Double)
    /// 共用一次貝他成功率，取得指定次數成功前的失敗數。
    case betaNegativeBinomial(successes: Int, alpha: Double, beta: Double)
    case logarithmicSeries(probability: Double)
    case yuleSimon(shape: Double)
    case sibuya(shape: Double)
    case gaussKuzmin
    /// 無限 Zipf–Mandelbrot，k 從 1 起算，質量正比於 (k + offset)⁻ᵉˣᵖᵒⁿᵉⁿᵗ。
    case zeta(exponent: Double, offset: Double = 0)
    /// 中心右側的相鄰質量比為 decay，左側向外的比值預設相同。
    case discreteLaplace(location: Int = 0, decay: Double, leftDecay: Double? = nil)
    /// 下列四種取連續隨機變數的整數下界 floor(X)。
    case discreteWeibull(shape: Double, scale: Double)
    case discreteLomax(shape: Double, scale: Double)
    case discreteLogistic(location: Double, scale: Double)
    case discreteLogNormal(logMean: Double, logStandardDeviation: Double)

    func bounds() throws -> (Int?, Int?) {
        switch self {
        case .geometric(let p):
            guard p > 0, p <= 1 else { throw ProbabilityError.invalidParameter("幾何成功率") }
            return (0, p == 1 ? 0 : nil)
        case .betaNegativeBinomial(let r, let a, let b):
            try ProbabilityMath.positive(a, b, a + b)
            guard (1...DiscreteMath.limit).contains(r) else { throw ProbabilityError.invalidParameter("成功次數") }
            return (0, nil)
        case .logarithmicSeries(let p):
            guard p > 0, p < 1 else { throw ProbabilityError.invalidParameter("對數級數機率") }
            return (1, nil)
        case .yuleSimon(let s):
            try ProbabilityMath.positive(s)
            return (1, nil)
        case .sibuya(let s):
            guard s > 0, s <= 1 else { throw ProbabilityError.invalidParameter("Sibuya 形狀") }
            return (1, s == 1 ? 1 : nil)
        case .gaussKuzmin: return (1, nil)
        case .zeta(let s, let offset):
            guard s > 1, s.isFinite, offset > -1, offset <= Double(DiscreteMath.limit) else {
                throw ProbabilityError.invalidParameter("ζ 指數與位移")
            }
            return (1, nil)
        case .discreteLaplace(let m, let r, let left):
            let l = left ?? r
            guard r > 0, r < 1, l > 0, l < 1, (-DiscreteMath.limit...DiscreteMath.limit).contains(m) else {
                throw ProbabilityError.invalidParameter("離散 Laplace 位置或衰減率")
            }
            return (nil, nil)
        case .discreteWeibull(let a, let b), .discreteLomax(let a, let b):
            try ProbabilityMath.positive(a, b)
            return (0, nil)
        case .discreteLogistic(let m, let s), .discreteLogNormal(let m, let s):
            guard m.isFinite else { throw ProbabilityError.invalidParameter("位置") }
            try ProbabilityMath.positive(s)
            if case .discreteLogistic = self { return (nil, nil) }
            return (0, nil)
        }
    }

    /// log(1−exp(−exp(x)))，在指數下溢前直接使用 x。
    private static func logEvent(_ x: Double) -> Double {
        x < -36 ? x : DiscreteMath.logComplement(-exp(x))
    }

    public func logProbability(of k: Int) throws -> Double {
        let (lo, hi) = try bounds()
        if k < (lo ?? Int.min) || k > (hi ?? Int.max) { return -.infinity }
        if lo != nil && lo == hi { return 0 }
        try DiscreteMath.checkIndex(k)
        let x = Double(k), result: Double
        switch self {
        case .geometric(let p): result = log(p) + x * log1p(-p)
        case .betaNegativeBinomial(let r, let a, let b):
            guard k <= DiscreteMath.limit - r else { throw ProbabilityError.numerical("總試驗數") }
            result = try DiscreteMath.betaBinomialLog(r, k + r, a, b) - log1p(x / Double(r))
        case .logarithmicSeries(let p):
            result = x * log(p) - log(x) - log(-log1p(-p))
        case .yuleSimon(let shape):
            let survival = -DiscreteSeries.logProduct(k - 1, delta: shape)
            result = survival - ProbabilityMath.softplus(log(x) - log(shape))
        case .sibuya(let shape):
            result = DiscreteSeries.logProduct(k - 1, delta: -shape) + log(shape) - log(x)
        case .gaussKuzmin:
            result = log(log1p(1 / (x * (x + 2)))) - log(log(2.0))
        case .zeta(let s, let offset):
            let a = 1 + offset
            result = -s * log1p((x - 1) / a) - log(DiscreteSeries.powerSums(s, a).z)
        case .discreteLaplace(let m, let r, let left):
            let l = left ?? r, d = k - m
            let mode = log1p(-r) + log1p(-l) - log(-expm1(log(r) + log(l)))
            result = mode + Double(abs(d)) * log(d < 0 ? l : r)
        case .discreteWeibull(let shape, let scale):
            let previous = k == 0 ? 0 : exp(shape * ProbabilityMath.logRatio(x, scale))
            let change = k == 0 ? 0 : Self.logEvent(log(shape) + log(log1p(1 / x)))
            result = -previous + Self.logEvent(shape * ProbabilityMath.logRatio(x + 1, scale) + change)
        case .discreteLomax(let shape, let scale):
            let previous = -shape * ProbabilityMath.softplus(log(x) - log(scale))
            let change = ProbabilityMath.softplus(-log(x + scale))
            result = previous + Self.logEvent(log(shape) + log(change))
        case .discreteLogistic(let m, let scale):
            let a = ProbabilityMath.softplus((x - m) / scale)
            let b = ProbabilityMath.softplus((m - (x + 1)) / scale)
            result = Self.logEvent(-log(scale)) - a - b
        case .discreteLogNormal(let m, let scale):
            if k == 0 { return try tails(at: 0).logLower }
            let a = (log(x) - m) / scale, width = log1p(1 / x) / scale
            if width * max(1, abs(a)) < 1e-4 {
                let center = a + width / 2, t = center * width
                result = log(log1p(1 / x)) - log(scale) - ProbabilityMath.halfLogTwoPi
                    - center * center / 2 + log1p((t * t - width * width) / 24)
            } else {
                result = try DiscreteMath.difference(tails(at: k - 1), tails(at: k))
            }
        }
        return try DiscreteMath.checkedLog(result)
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let (lo, hi) = try bounds()
        if let lo, k < lo { return .below }
        if let hi, k >= hi { return .above }
        try DiscreteMath.checkIndex(k)
        let x = Double(k + 1)
        switch self {
        case .geometric(let p): return try .fromLog(x * log1p(-p), upper: true)
        case .betaNegativeBinomial(let r, let a, let b):
            guard k <= DiscreteMath.limit - r else { throw ProbabilityError.numerical("總試驗數") }
            // 首 k+r 次中成功未達 r 次，等價於等待期間有超過 k 次失敗。
            return try DiscreteMath.betaBinomialTails(r - 1, k + r, a, b).reversed
        case .logarithmicSeries(let p):
            return try .fromLog(DiscreteSeries.logSeriesUpper(k, p), upper: true)
        case .yuleSimon(let shape):
            return try .fromLog(-DiscreteSeries.logProduct(k, delta: shape), upper: true)
        case .sibuya(let shape):
            return try .fromLog(DiscreteSeries.logProduct(k, delta: -shape), upper: true)
        case .gaussKuzmin:
            return try .fromLog(log(log1p(1 / x)) - log(log(2.0)), upper: true)
        case .zeta(let s, let offset):
            return try DiscreteSeries.zetaTails(k, s, 1 + offset)
        case .discreteLaplace(let m, let r, let left):
            let l = left ?? r
            if k < m {
                let factor = -log1p(r * (1 - l) / (1 - r))
                return try .fromLog(Double(m - k) * log(l) + factor)
            }
            let factor = -log1p(l * (1 - r) / (1 - l))
            return try .fromLog(Double(k - m + 1) * log(r) + factor, upper: true)
        case .discreteWeibull(let shape, let scale):
            let logH = shape * ProbabilityMath.logRatio(x, scale)
            if logH < -36 { return try .fromLog(logH) }
            return try .fromLog(-exp(logH), upper: true)
        case .discreteLomax(let shape, let scale):
            let h = ProbabilityMath.softplus(log(x) - log(scale))
            if shape * h < 1e-16 { return try .fromLog(log(shape) + log(h)) }
            return try .fromLog(-shape * h, upper: true)
        case .discreteLogistic(let m, let scale):
            let u = (x - m) / scale
            return try .fromLog(-ProbabilityMath.softplus(abs(u)), upper: u >= 0)
        case .discreteLogNormal(let m, let scale):
            return try ProbabilityMath.normalTails((log(x) - m) / scale)
        }
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let (l, h) = try bounds()
        return try DiscreteMath.quantile(p, upper: upperTail, low: l, high: h, tails: tails)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        _ = try bounds()
        if case .betaNegativeBinomial(let r, let a, let b) = self {
            let p = try rng.beta(alpha: a, beta: b)
            guard p > 0 else { throw ProbabilityError.numerical("隨機成功率") }
            return try CountDistribution.negativeBinomial(successes: Double(r), probability: p).sample(using: &rng)
        }
        return try quantile(rng.uniform())
    }
}
