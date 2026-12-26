import Foundation

/// 獨立卡方的線性組合 Q = Σ wᵢ χ²(νᵢ, δᵢ) + σZ，也就是常態變數二次型的分配。
///
/// δᵢ 是非中央參數（位移平方和），Z 為獨立標準常態。權重可正可負，矩陣的特徵值由呼叫端計算。
public struct WeightedChiSquareDistribution: ContinuousLaw, Equatable {
    public let weights: [Double]
    public let degreesOfFreedom: [Double]
    public let noncentralities: [Double]
    public let normalStandardDeviation: Double
    private let form: QuadraticForm
    /// 以標準差為單位計算，避免權重的量級影響積分。
    private let scale: Double

    /// 省略 degreesOfFreedom 時各項自由度為 1，省略 noncentralities 時均為中央卡方。
    public init(
        weights: [Double], degreesOfFreedom: [Double]? = nil, noncentralities: [Double]? = nil,
        normalStandardDeviation: Double = 0
    ) throws {
        let df = degreesOfFreedom ?? [Double](repeating: 1, count: weights.count)
        let shifts = noncentralities ?? [Double](repeating: 0, count: weights.count)
        guard df.count == weights.count, shifts.count == weights.count else {
            throw ProbabilityError.invalidParameter("權重、自由度與非中央參數的個數")
        }
        guard weights.allSatisfy(\.isFinite), df.allSatisfy({ $0 / 2 > 0 && $0.isFinite }),
              shifts.allSatisfy({ $0 >= 0 && $0.isFinite }),
              normalStandardDeviation >= 0, normalStandardDeviation.isFinite else {
            throw ProbabilityError.invalidParameter("卡方加權和的權重、自由度、非中央參數或常態標準差")
        }
        guard weights.contains(where: { $0 != 0 }) || normalStandardDeviation > 0 else {
            throw ProbabilityError.invalidParameter("卡方加權和至少需一個非零權重或常態項")
        }
        self.weights = weights
        self.degreesOfFreedom = df
        self.noncentralities = shifts
        self.normalStandardDeviation = normalStandardDeviation

        // 先除以最大權重，避免平方溢位。
        let largest = max(weights.map(abs).max() ?? 0, normalStandardDeviation)
        let relative = weights.map { $0 / largest }, sigma = normalStandardDeviation / largest
        let variance = compensatedSum(relative.indices.lazy.map {
            2 * relative[$0] * relative[$0] * (df[$0] + 2 * shifts[$0])
        }) + sigma * sigma
        scale = largest * sqrt(variance)
        guard variance.isFinite, scale.isFinite, scale > 0 else {
            throw ProbabilityError.numerical("卡方加權和的變異數")
        }
        let unit = sqrt(variance)
        form = QuadraticForm(relative.map { $0 / unit }, df, shifts, sigma / unit)
    }

    public static func == (a: Self, b: Self) -> Bool {
        a.weights == b.weights && a.degreesOfFreedom == b.degreesOfFreedom
            && a.noncentralities == b.noncentralities && a.normalStandardDeviation == b.normalStandardDeviation
    }

    public func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if !x.isFinite { return -.infinity }
        return try form.logDensity(x / scale) - log(scale)
    }

    public func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if !x.isFinite { return x > 0 ? .above : .below }
        return try form.tails(x / scale)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Double {
        let q = try form.quantile(p, upperTail) * scale
        guard q.isFinite || p == 0 || p == 1 else { throw ProbabilityError.numerical("卡方加權和的分位數") }
        return q
    }

    public func moments() throws -> DistributionMoments {
        let mean = compensatedSum(weights.indices.lazy.map { weights[$0] * (degreesOfFreedom[$0] + noncentralities[$0]) })
        return try .init(mean, scale * scale)
    }

    public func sample(using rng: inout SimulationRNG) throws -> Double {
        var sum = CompensatedSum()
        for (i, w) in weights.enumerated() where w != 0 {
            sum.add(try w * ContinuousDistribution.chiSquare(
                degreesOfFreedom: degreesOfFreedom[i], noncentrality: noncentralities[i]
            ).sample(using: &rng))
        }
        if normalStandardDeviation > 0 { sum.add(normalStandardDeviation * rng.standardNormal()) }
        return try RandomMath.finite(sum.value)
    }
}

/// 變異數為 1 的卡方加權和。相同權重的項合併，只剩單一項時直接使用卡方或常態。
struct QuadraticForm: CumulantFunction, Sendable {
    private struct Term {
        var weight, df, shift: Double
    }

    private let terms: [Term]
    private let sigma: Double
    let domain: (lower: Double, upper: Double)

    init(_ weights: [Double], _ df: [Double], _ shifts: [Double], _ sigma: Double) {
        var terms: [Term] = []
        for i in weights.indices.sorted(by: { weights[$0] < weights[$1] }) where weights[i] != 0 {
            if let last = terms.last, last.weight == weights[i] {
                terms[terms.count - 1].df += df[i]
                terms[terms.count - 1].shift += shifts[i]
            } else {
                terms.append(Term(weight: weights[i], df: df[i], shift: shifts[i]))
            }
        }
        self.terms = terms
        self.sigma = sigma
        let low = terms.first?.weight ?? 0, high = terms.last?.weight ?? 0
        domain = (low < 0 ? 0.5 / low : -.infinity, high > 0 ? 0.5 / high : .infinity)
    }

    private var totalDF: Double { terms.reduce(0) { $0 + $1.df } }
    private var mean: Double { compensatedSum(terms.lazy.map { $0.weight * ($0.df + $0.shift) }) }
    private var isPositive: Bool { sigma == 0 && terms.allSatisfy { $0.weight > 0 } }
    private var isNegative: Bool { sigma == 0 && terms.allSatisfy { $0.weight < 0 } }
    private var reflected: Self {
        Self(terms.map { -$0.weight }, terms.map(\.df), terms.map(\.shift), sigma)
    }

    /// 單一卡方項的分配，權重須為正。
    private var single: (ContinuousDistribution, Double)? {
        if terms.isEmpty { return (.normal(), sigma) }
        guard terms.count == 1, sigma == 0, terms[0].weight > 0 else { return nil }
        return (.chiSquare(degreesOfFreedom: terms[0].df, noncentrality: terms[0].shift), terms[0].weight)
    }

    func values(_ s: Double) -> (Double, Double, Double, Double) {
        let v = sigma * sigma
        var k0 = CompensatedSum(0.5 * v * s * s), k1 = CompensatedSum(v * s), k2 = v, k3 = 0.0
        for t in terms {
            let w = t.weight, r = 1 - 2 * w * s, a = w / r
            k0.add(-0.5 * t.df * log1p(-2 * w * s) + t.shift * s * a)
            k1.add(a * (t.df + t.shift / r))
            k2 += 2 * a * a * (t.df + 2 * t.shift / r)
            k3 += 8 * a * a * a * (t.df + 3 * t.shift / r)
        }
        return (k0.value, k1.value, k2, k3)
    }

    func increment(from c: Double, by d: ComplexValue) -> ComplexValue {
        let v = 0.5 * sigma * sigma
        var sum = v * (d * ComplexValue(re: 2 * c + d.re, im: d.im))
        for t in terms {
            let r = 1 - 2 * t.weight * c, a = t.weight / r
            let z = (-2 * a) * d
            sum = sum + (-0.5 * t.df) * z.logOnePlus
            if t.shift > 0 {
                // s/(1−2ws) 在 c 與 c+d 的差為 d / (r² (1+z))。
                sum = sum + (t.shift * a / r) * (d * ComplexValue(re: 1 + z.re, im: z.im).inverse)
            }
        }
        return sum
    }

    func logDensity(_ x: Double) throws -> Double {
        if let (base, w) = single { return try base.logDensity(at: x / w) - log(w) }
        if isNegative { return try reflected.logDensity(-x) }
        if isPositive {
            if x < 0 { return -.infinity }
            if x == 0 {
                if totalDF != 2 { return totalDF < 2 ? .infinity : -.infinity }
                return -log(2.0) - 0.5 * compensatedSum(terms.lazy.map { $0.df * log($0.weight) + $0.shift })
            }
        }
        // 正負權重並存時，自由度總和不大於 2 的密度在原點發散。
        if x == 0 && sigma == 0 && totalDF <= 2 { return .infinity }
        return try CumulantInversion.logValue(self, at: x, .density)
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        if let (base, w) = single { return try base.tails(at: x / w) }
        if isNegative { return x >= 0 ? .above : try reflected.tails(-x).reversed }
        if isPositive && x <= 0 { return .below }
        var upper = x > mean
        var value = try min(0, CumulantInversion.logValue(self, at: x, upper ? .upper : .lower))
        if value > log(0.75) {
            upper.toggle()
            value = try min(0, CumulantInversion.logValue(self, at: x, upper ? .upper : .lower))
        }
        return try .fromLog(value, upper: upper)
    }

    func quantile(_ p: Double, _ upperTail: Bool) throws -> Double {
        if let (base, w) = single { return try base.quantile(p, upperTail: upperTail) * w }
        if isNegative { return try -reflected.quantile(p, !upperTail) }
        if isPositive { return try StatisticQuantile.solve(p, upperTail, start: log(mean), tails: tails) }
        return try StatisticQuantile.solve(p, upperTail, lower: -.infinity, start: asinh(mean), tails: tails)
    }
}
