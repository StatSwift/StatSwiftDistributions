import Foundation

/// 位置尺度、極值、兩側尺度及偏斜分配。參數和有限端點的慣例見 docs/Real.md。
public enum RealDistribution: ContinuousLaw, Sendable, Equatable {
    case gumbelMax(location: Double = 0, scale: Double = 1)
    case gumbelMin(location: Double = 0, scale: Double = 1)
    /// ξ 為極值指數，1 + ξ (x − μ) / σ > 0。SciPy 的形狀參數為 −ξ。
    case generalizedExtremeValue(shape: Double, location: Double = 0, scale: Double = 1)
    /// 密度正比於 exp(−|z|ᵝ)。
    case generalizedNormal(shape: Double, location: Double = 0, scale: Double = 1)
    case hyperbolicSecant(location: Double = 0, scale: Double = 1)
    case moyal(location: Double = 0, scale: Double = 1)
    case logGamma(shape: Double, location: Double = 0, scale: Double = 1)
    case logitBeta(alpha: Double, beta: Double, location: Double = 0, scale: Double = 1)
    case doubleGamma(shape: Double, location: Double = 0, scale: Double = 1)
    case doubleWeibull(shape: Double, location: Double = 0, scale: Double = 1)
    /// Z / U^(1/shape)，Z 為標準常態，U 為獨立均勻亂數。
    case slash(shape: Double = 1, location: Double = 0, scale: Double = 1)
    case splitNormal(location: Double = 0, leftScale: Double, rightScale: Double)
    case splitStudentT(degreesOfFreedom: Double, location: Double = 0, leftScale: Double, rightScale: Double)
    case splitLogistic(location: Double = 0, leftScale: Double, rightScale: Double)
    case asymmetricLaplace(location: Double = 0, leftScale: Double, rightScale: Double)
    /// 位置兩側可使用不同的冪次 β 與尺度 s，接合點的密度連續。
    case twoPiecePower(leftShape: Double, rightShape: Double, location: Double = 0, leftScale: Double, rightScale: Double)
    /// McDonald–Newey 廣義 t，尾部動差的存在條件取決於 power × shape。
    case generalizedT(power: Double, shape: Double, location: Double = 0, scale: Double = 1)
    /// 兩側尾厚度可不同的 Jones–Faddy t。
    case jonesFaddyT(alpha: Double, beta: Double, location: Double = 0, scale: Double = 1)
    case skewNormal(shape: Double, location: Double = 0, scale: Double = 1)
    /// Azzalini–Capitanio 偏斜 t，以獨立卡方亂數縮放偏斜常態。
    case skewT(degreesOfFreedom: Double, shape: Double, location: Double = 0, scale: Double = 1)
    /// 常態與獨立指數亂數的和。mean 和 sd 屬於常態項。
    case exGaussian(mean: Double = 0, sd: Double = 1, rate: Double)
    /// 常態加上右側指數項，再減去左側指數項。三項獨立。
    case normalLaplace(mean: Double = 0, sd: Double = 1, leftRate: Double, rightRate: Double)
    case johnsonSU(gamma: Double, delta: Double, location: Double = 0, scale: Double = 1)
    case sinhArcsinh(skewness: Double, tailweight: Double, location: Double = 0, scale: Double = 1)
    case tukeyLambda(shape: Double, location: Double = 0, scale: Double = 1)
    case tukeyGH(g: Double, h: Double, location: Double = 0, scale: Double = 1)

    func parameters() throws -> (Double, Double) {
        let location: Double, scale: Double
        switch self {
        case .gumbelMax(let m,let s), .gumbelMin(let m,let s), .hyperbolicSecant(let m,let s), .moyal(let m,let s):
            (location,scale) = (m,s)
        case .generalizedExtremeValue(let a,let m,let s), .tukeyLambda(let a,let m,let s),
             .skewNormal(let a,let m,let s):
            guard a.isFinite else { throw ProbabilityError.invalidParameter("形狀") }
            (location,scale) = (m,s)
        case .generalizedNormal(let a,let m,let s), .logGamma(let a,let m,let s),
             .doubleGamma(let a,let m,let s), .doubleWeibull(let a,let m,let s),
             .slash(let a,let m,let s), .exGaussian(let m,let s,let a):
            try ProbabilityMath.positive(a)
            (location,scale) = (m,s)
        case .logitBeta(let a,let b,let m,let s), .jonesFaddyT(let a,let b,let m,let s),
             .generalizedT(let a,let b,let m,let s), .normalLaplace(let m,let s,let a,let b):
            try ProbabilityMath.positive(a,b)
            (location,scale) = (m,s)
        case .skewT(let n,let a,let m,let s):
            try ProbabilityMath.positive(n / 2)
            guard a.isFinite else { throw ProbabilityError.invalidParameter("偏斜參數") }
            (location,scale) = (m,s)
        case .johnsonSU(let a,let b,let m,let s), .sinhArcsinh(let a,let b,let m,let s):
            guard a.isFinite else { throw ProbabilityError.invalidParameter("偏斜參數") }
            try ProbabilityMath.positive(b)
            (location,scale) = (m,s)
        case .tukeyGH(let g,let h,let m,let s):
            guard g.isFinite, h.isFinite, h >= 0 else { throw ProbabilityError.invalidParameter("Tukey g 與 h") }
            (location,scale) = (m,s)
        case .splitStudentT(let n,let m,let l,let r):
            try ProbabilityMath.positive(n / 2,l,r)
            (location,scale) = (m,1)
        case .splitNormal(let m,let l,let r), .splitLogistic(let m,let l,let r),
             .asymmetricLaplace(let m,let l,let r):
            try ProbabilityMath.positive(l,r)
            (location,scale) = (m,1)
        case .twoPiecePower(let a,let b,let m,let l,let r):
            try ProbabilityMath.positive(a,b,l,r)
            (location,scale) = (m,1)
        }
        guard location.isFinite else { throw ProbabilityError.invalidParameter("位置") }
        try ProbabilityMath.positive(scale)
        return (location,scale)
    }

    func bounds(_ m: Double, _ s: Double) -> (Double, Double) {
        switch self {
        case .generalizedExtremeValue(let a,_,_) where a != 0, .tukeyGH(let a,0,_,_) where a != 0:
            return a > 0 ? (m - s / a, .infinity) : (-.infinity, m - s / a)
        case .tukeyLambda(let a,_,_) where a > 0: return (m - s / a, m + s / a)
        default: return (-.infinity,.infinity)
        }
    }

    public func logDensity(at x: Double) throws -> Double {
        let (m,s) = try parameters(), (l,r) = bounds(m,s)
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if !x.isFinite || x < l || x > r { return -.infinity }
        if x == l || x == r {
            switch self {
            case .generalizedExtremeValue(let a,_,_) where a <= -1: return a == -1 ? -log(s) : .infinity
            case .tukeyLambda(let a,_,_) where a >= 1: return a == 1 ? -RealLawMath.logTwo - log(s) : -log(s)
            default: return -.infinity
            }
        }
        let z = RealLawMath.standardized(x,m,s)
        let value = try standardLogDensity(z) - log(s)
        guard !value.isNaN else { throw ProbabilityError.numerical("實軸分配對數密度") }
        return value
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        let (m,s) = try parameters(), (l,r) = bounds(m,s)
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= l { return .below }
        if x >= r { return .above }
        return try standardTails(RealLawMath.standardized(x,m,s))
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let (m,s) = try parameters(), (l,r) = bounds(m,s)
        let q = try RealQuantile(p, upperTail: upperTail)
        if q.u == 0 { return q.upper ? r : l }
        let z = try standardQuantile(q)
        return try RealLawMath.finite(min(r,max(l,m.addingProduct(s,z))))
    }
}
