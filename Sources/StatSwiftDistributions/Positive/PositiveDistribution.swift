import Foundation

/// 正半軸上的連續分配。尺度皆為乘數，個別參數慣例詳見 docs/Positive.md。
public enum PositiveDistribution: Equatable, ContinuousLaw {
    /// 雙尾 Kolmogorov–Smirnov 統計量 √n Dₙ 的極限分配。
    case kolmogorov
    case rayleigh(scale: Double = 1)
    case chi(degreesOfFreedom: Double, scale: Double = 1)
    case maxwell(scale: Double = 1)
    /// 非中央參數為位移長度除以尺度，平方後為非中央卡方的非中央參數。
    case rice(noncentrality: Double, scale: Double = 1)
    case noncentralChi(degreesOfFreedom: Double, noncentrality: Double, scale: Double = 1)
    /// spread 為平方的期望值，形狀不得小於 1/2。
    case nakagami(shape: Double, spread: Double = 1)
    /// shape 為兩個常態標準差之比（小者除以大者），spread 為平方的期望值。
    case hoyt(shape: Double, spread: Double = 1)

    /// Y 為形狀 shape、率 1 的伽瑪，X = scale × Y^(1/power)。
    case generalizedGamma(shape: Double, power: Double, scale: Double = 1)
    /// X = scale × Y^(−1/power)。
    case inverseGeneralizedGamma(shape: Double, power: Double, scale: Double = 1)
    /// X = scale / χ²，自由度不乘進尺度。
    case inverseChiSquare(degreesOfFreedom: Double, scale: Double = 1)
    case levy(scale: Double = 1)

    case halfNormal(scale: Double = 1)
    case halfGeneralizedNormal(shape: Double, scale: Double = 1)
    case halfStudentT(degreesOfFreedom: Double, scale: Double = 1)
    case halfCauchy(scale: Double = 1)
    case halfLogistic(scale: Double = 1)
    case foldedNormal(mean: Double, sd: Double = 1)
    case foldedCauchy(location: Double, scale: Double = 1)

    case betaPrime(alpha: Double, beta: Double, scale: Double = 1)
    /// X = scale × (U/(1−U))^(1/power)，U 服從貝他分配。
    case generalizedBetaPrime(alpha: Double, beta: Double, power: Double, scale: Double = 1)
    case logLogistic(shape: Double, scale: Double = 1)
    case burrXII(shape: Double, tail: Double, scale: Double = 1)
    case dagum(shape: Double, power: Double, scale: Double = 1)
    case doublePareto(upperShape: Double, lowerShape: Double, scale: Double = 1)
    case doubleParetoLogNormal(logMean: Double, logSD: Double, upperShape: Double, lowerShape: Double)
    /// 生存函數為對數常態生存函數之 power 次方。
    case powerLogNormal(power: Double, logMean: Double = 0, logSD: Double = 1)

    case inverseGaussian(mean: Double, shape: Double)
    /// mean 及 shape 指取倒數前的逆高斯參數。
    case reciprocalInverseGaussian(mean: Double, shape: Double)
    /// y = x/scale，密度正比於 y^(order−1) exp(−concentration × (y + 1/y)/2)。
    case generalizedInverseGaussian(order: Double, concentration: Double, scale: Double = 1)

    private func model() throws -> any PositiveKernel {
        let logTwo = PositiveMath.logTwo
        switch self {
        case .kolmogorov: break
        case .hoyt(let q, let omega):
            try ProbabilityMath.positive(omega)
            guard q >= 0 && q <= 1 else { throw ProbabilityError.invalidParameter("Hoyt 軸比須介於 0 與 1") }
        case .powerLogNormal(let p, let m, let s):
            try ProbabilityMath.positive(p, s)
            guard m.isFinite else { throw ProbabilityError.invalidParameter("對數平均數") }
        case .rayleigh(let s), .maxwell(let s), .halfNormal(let s), .halfCauchy(let s),
             .halfLogistic(let s), .levy(let s):
            try ProbabilityMath.positive(s)
        case .chi(let n, let s), .halfStudentT(let n, let s), .inverseChiSquare(let n, let s):
            try ProbabilityMath.positive(n / 2, s)
        case .noncentralChi(let n, let d, let s):
            try ProbabilityMath.positive(n / 2, s)
            try PositiveMath.nonnegative(d)
        case .rice(let d, let s):
            try ProbabilityMath.positive(s)
            try PositiveMath.nonnegative(d)
        case .nakagami(let a, let omega):
            try ProbabilityMath.positive(a, omega)
            guard a >= 0.5 else { throw ProbabilityError.invalidParameter("Nakagami 形狀須至少為 1/2") }
        case .generalizedGamma(let a, let p, let s), .inverseGeneralizedGamma(let a, let p, let s),
             .betaPrime(let a, let p, let s), .burrXII(let a, let p, let s), .dagum(let a, let p, let s),
             .doublePareto(let a, let p, let s):
            try ProbabilityMath.positive(a, p, s)
        case .halfGeneralizedNormal(let a, let s), .logLogistic(let a, let s),
             .inverseGaussian(let a, let s), .reciprocalInverseGaussian(let a, let s):
            try ProbabilityMath.positive(a, s)
        case .generalizedBetaPrime(let a, let b, let p, let s):
            try ProbabilityMath.positive(a, b, p, s)
        case .foldedNormal(let m, let s), .foldedCauchy(let m, let s):
            try ProbabilityMath.positive(s)
            guard m.isFinite else { throw ProbabilityError.invalidParameter("摺疊前位置") }
        case .doubleParetoLogNormal(let m, let s, let a, let b):
            try ProbabilityMath.positive(s, a, b)
            guard m.isFinite else { throw ProbabilityError.invalidParameter("對數平均數") }
        case .generalizedInverseGaussian(let order, let c, let s):
            try ProbabilityMath.positive(c, s)
            guard order.isFinite else { throw ProbabilityError.invalidParameter("廣義逆高斯階數") }
        }
        switch self {
        case .kolmogorov: return PositiveKolmogorov()
        case .hoyt(let q, let omega): return PositiveHoyt(q: q, omega: omega)
        case .powerLogNormal(let p, let m, let s): return PositivePowerLogNormal(power: p, logMean: m, logSD: s)
        case .rayleigh(let s): return PositivePower(1, power: 2, scale: s, offset: -logTwo)
        case .chi(let n, let s): return PositivePower(n / 2, power: 2, scale: s, offset: -logTwo)
        case .maxwell(let s): return PositivePower(1.5, power: 2, scale: s, offset: -logTwo)
        case .rice(let d, let s): return PositiveNoncentralChi(df: 2, shift: d, scale: s)
        case .noncentralChi(let n, let d, let s): return PositiveNoncentralChi(df: n, shift: d, scale: s)
        case .nakagami(let a, let omega):
            return PositivePower(a, power: 2, scale: sqrt(omega), offset: log(a))
        case .generalizedGamma(let a, let p, let s): return PositivePower(a, power: p, scale: s)
        case .inverseGeneralizedGamma(let a, let p, let s): return PositivePower(a, power: -p, scale: s)
        case .inverseChiSquare(let n, let s): return PositivePower(n / 2, power: -1, scale: s, offset: -logTwo)
        case .levy(let s): return PositivePower(0.5, power: -1, scale: s, offset: -logTwo)
        case .halfNormal(let s): return PositivePower(0.5, power: 2, scale: s, offset: -logTwo)
        case .halfGeneralizedNormal(let a, let s):
            guard (1 / a).isFinite else { throw ProbabilityError.numerical("半廣義常態形狀的倒數") }
            return PositivePower(1 / a, power: a, scale: s)
        case .halfStudentT(let n, let s): return PositivePower(0.5, beta: n / 2, power: 2, scale: s, offset: -log(n))
        case .halfCauchy(let s): return PositiveFoldedCauchy(location: 0, scale: s)
        case .halfLogistic(let s): return PositiveHalfLogistic(scale: s)
        case .foldedNormal(let m, let s): return PositiveFoldedNormal(mean: abs(m), sd: s)
        case .foldedCauchy(let m, let s): return PositiveFoldedCauchy(location: abs(m), scale: s)
        case .betaPrime(let a, let b, let s): return PositivePower(a, beta: b, power: 1, scale: s)
        case .generalizedBetaPrime(let a, let b, let p, let s): return PositivePower(a, beta: b, power: p, scale: s)
        case .logLogistic(let a, let s): return PositivePower(1, beta: 1, power: a, scale: s)
        case .burrXII(let a, let b, let s): return PositivePower(1, beta: b, power: a, scale: s)
        case .dagum(let a, let b, let s): return PositivePower(b, beta: 1, power: a, scale: s)
        case .doublePareto(let a, let b, let s):
            return PositiveDoublePareto(logMean: log(s), logSD: 0, a: a, b: b, scale: s)
        case .doubleParetoLogNormal(let m, let s, let a, let b):
            return PositiveDoublePareto(logMean: m, logSD: s, a: a, b: b, scale: nil)
        case .inverseGaussian(let m, let l): return PositiveInverseGaussian(mean: m, shape: l, reciprocal: false)
        case .reciprocalInverseGaussian(let m, let l): return PositiveInverseGaussian(mean: m, shape: l, reciprocal: true)
        case .generalizedInverseGaussian(let p, let c, let s):
            return try PositiveGIG(order: p, concentration: c, scale: s)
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
