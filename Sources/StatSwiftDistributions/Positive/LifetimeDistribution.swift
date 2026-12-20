import Foundation

/// 壽命、可靠度與超額損失的連續分配。時間起點為零，成長率採自然指數。
public enum LifetimeDistribution: Equatable, ContinuousLaw {
    case lomax(shape: Double, scale: Double = 1)
    /// 形狀 ξ 為零時為指數分配，ξ < 0 時右端為 −scale/ξ。
    case generalizedPareto(shape: Double, scale: Double = 1)
    case frechet(shape: Double, scale: Double = 1)
    case birnbaumSaunders(shape: Double, scale: Double = 1)

    /// 危險率 h(x) = rate × exp(growth × x)。
    case gompertz(rate: Double, growth: Double)
    /// 危險率 h(x) = constant + rate × exp(growth × x)。
    case gompertzMakeham(rate: Double, growth: Double, constant: Double)
    /// 危險率 h(x) = rate + slope × x。
    case linearFailureRate(rate: Double, slope: Double)
    /// 危險率 h(x) = rate + increment × (1 − exp(−speed × x))。
    case generalizedExponential(rate: Double, increment: Double, speed: Double)

    /// 累積分配函數為形狀 shape、尺度 scale 的 Weibull 累積分配函數之 power 次方。
    case exponentiatedWeibull(shape: Double, power: Double, scale: Double = 1)
    /// 累積危險率 H(x) = rate × (exp(x^shape) − 1)。
    case chen(shape: Double, rate: Double)
    case lindley(rate: Double)
    case powerLindley(shape: Double, rate: Double)
    /// 一系列獨立指數等待時間之和，各階段率可重複。
    case hypoexponential(rates: [Double])

    private func model() throws -> any PositiveKernel {
        switch self {
        case .lomax(let a, let s):
            try ProbabilityMath.positive(a, s)
            return PositivePower(1, beta: a, power: 1, scale: s)
        case .generalizedPareto(let a, let s):
            try ProbabilityMath.positive(s)
            guard a.isFinite else { throw ProbabilityError.invalidParameter("廣義 Pareto 形狀") }
            guard a >= 0 || -s / a > 0 else { throw ProbabilityError.numerical("廣義 Pareto 右端") }
            return PositivePareto(shape: a, scale: s)
        case .frechet(let a, let s):
            try ProbabilityMath.positive(a, s)
            return PositivePower(1, power: -a, scale: s)
        case .birnbaumSaunders(let a, let s):
            try ProbabilityMath.positive(a, s)
            return PositiveFatigue(shape: a, scale: s)
        case .gompertz(let r, let g):
            try ProbabilityMath.positive(r)
            try PositiveMath.nonnegative(g)
            return PositiveFailureRate.gompertz(r, g, 0)
        case .gompertzMakeham(let r, let g, let c):
            try PositiveMath.nonnegative(r, g, c)
            guard max(r, c) > 0 else { throw ProbabilityError.invalidParameter("危險率恆為零") }
            return PositiveFailureRate.gompertz(r, g, c)
        case .linearFailureRate(let r, let slope):
            try PositiveMath.nonnegative(r, slope)
            guard max(r, slope) > 0 else { throw ProbabilityError.invalidParameter("危險率恆為零") }
            return PositiveFailureRate.linear(r, slope)
        case .generalizedExponential(let r, let b, let c):
            try PositiveMath.nonnegative(r, b, c)
            guard r > 0 || (b > 0 && c > 0) else { throw ProbabilityError.invalidParameter("危險率恆為零") }
            return PositiveFailureRate.saturating(r, b, c)
        case .exponentiatedWeibull(let a, let b, let s):
            try ProbabilityMath.positive(a, b, s)
            return PositiveLifetimePower(shape: a, parameter: b, scale: s, chen: false)
        case .chen(let a, let rate):
            try ProbabilityMath.positive(a, rate)
            return PositiveLifetimePower(shape: a, parameter: rate, scale: 1, chen: true)
        case .lindley(let rate):
            try ProbabilityMath.positive(rate)
            return PositiveLindley(shape: 1, rate: rate)
        case .powerLindley(let a, let rate):
            try ProbabilityMath.positive(a, rate)
            return PositiveLindley(shape: a, rate: rate)
        case .hypoexponential(let rates):
            guard !rates.isEmpty, rates.allSatisfy({ $0 > 0 && $0.isFinite }) else {
                throw ProbabilityError.invalidParameter("至少需要一個有限正的階段率")
            }
            return PositiveHypoexponential(rates: rates)
        }
    }

    public func logDensity(at x: Double) throws -> Double { try model().checkedLogDensity(x) }
    public func tails(at x: Double) throws -> ProbabilityTails { try model().checkedTails(x) }
    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        try model().checkedQuantile(p, upper: upperTail)
    }
    public func moments() throws -> DistributionMoments { try model().moments() }
    public func sample(using rng: inout SimulationRNG) throws -> Double { try model().checkedSample(&rng) }
}
