import Foundation

/// 每個個體獨立產生卜瓦松數目的子代。rate 或 dispersion 取 1 的臨界情形仍會滅絕，平均數發散。
public enum BranchingDistribution: IntegerLaw, Equatable {
    /// 從 ancestors 個祖先起算的總個體數。每個個體的平均子代數為 rate。
    case borel(rate: Double, ancestors: Int = 1)
    /// 初代個數服從卜瓦松分配，平均為 rate。每個個體的平均子代數為 dispersion。
    case generalizedPoisson(rate: Double, dispersion: Double)

    private func parameters() throws -> (offset: Int, initial: Double, offspring: Double) {
        switch self {
        case .borel(let rate, let ancestors):
            guard (0...1).contains(rate), (1...DiscreteMath.limit).contains(ancestors) else {
                throw ProbabilityError.invalidParameter("Borel 子代率或祖先數")
            }
            return (ancestors, Double(ancestors) * rate, rate)
        case .generalizedPoisson(let rate, let dispersion):
            guard rate >= 0, rate.isFinite, (0...1).contains(dispersion) else {
                throw ProbabilityError.invalidParameter("一般化卜瓦松初代率或子代率")
            }
            return (0, rate, dispersion)
        }
    }

    public func logProbability(of k: Int) throws -> Double {
        let (offset, a, b) = try parameters()
        if k < offset { return -.infinity }
        if a == 0 { return k == offset ? 0 : -.infinity }
        try DiscreteMath.checkIndex(k)
        return try DiscreteMath.checkedLog(BranchingSeries(a: a, b: b).logMass(Double(k - offset)))
    }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let (offset, a, b) = try parameters()
        if k < offset { return .below }
        if a == 0 { return .above }
        try DiscreteMath.checkIndex(k)
        if b == 0 { return try CountDistribution.poisson(rate: a).tails(at: k) }
        if k == offset { return try .fromLog(-a) }
        let series = BranchingSeries(a: a, b: b), x = Double(k - offset)
        if x < min(a / (1 - b), max(8, 4 * a * a)) {
            let lower = try series.logSum(start: x, upward: false)
            if lower < -0.125 { return try .fromLog(lower) }
        }
        return try .fromLog(series.logSum(start: x + 1, upward: true), upper: true)
    }

    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let (offset, a, _) = try parameters()
        return try DiscreteMath.quantile(p, upper: upperTail, low: offset, high: a == 0 ? offset : nil, tails: tails)
    }

    public func moments() throws -> DistributionMoments {
        let (offset, a, b) = try parameters()
        if a == 0 { return try .init(Double(offset), 0) }
        if b == 1 { return try .init(nil, nil) }
        let mean = a / (1 - b)
        return try .init(Double(offset) + mean, mean / (1 - b) / (1 - b))
    }

    public func sample(using rng: inout SimulationRNG) throws -> Int {
        let (offset, a, b) = try parameters()
        if a == 0 { return offset }
        if b >= 0.99 { return try quantile(rng.uniform()) }
        var total = offset, generation = try rng.poisson(rate: a)
        for _ in 0..<100_000 {
            if generation == 0 { return total }
            guard generation <= DiscreteMath.limit - total else { throw ProbabilityError.numerical("總個體數") }
            total += generation
            generation = try rng.poisson(rate: b * Double(generation))
        }
        throw ProbabilityError.didNotConverge("分枝過程抽樣")
    }
}

/// 偏移後的 Borel–Tanner 與一般化卜瓦松共用 a/(a+bx) · Pois(x;a+bx)。
/// https://www.itl.nist.gov/div898/software/dataplot/refman2/auxillar/lpopdf.htm
private struct BranchingSeries {
    let a: Double, b: Double

    private func cost(_ x: Double) -> Double {
        let delta = a / x + (b - 1)
        if abs(delta) < 0.5 { return x * ProbabilityMath.logRemainder(delta) }
        let rate = a + b * x
        return rate - x - x * ProbabilityMath.logRatio(rate, x)
    }

    func logMass(_ x: Double) -> Double {
        if x == 0 { return -a }
        let rate = a + b * x
        let poisson: Double
        if x < 10 {
            poisson = ProbabilityMath.gammaFront(x, z: rate, logZ: log(rate)) - log(x)
        } else {
            poisson = -cost(x) - log(x) / 2 - ProbabilityMath.halfLogTwoPi - ProbabilityMath.correction(x)
        }
        return poisson + ProbabilityMath.logRatio(a, rate)
    }

    /// 由 Stirling 下界，p(x) ≤ (a/b) x⁻³ᐟ² exp(−cost(x))/√(2π)。
    /// 越過平均數後 cost 遞增。臨界情形則用 cost ≥ 0 控制上尾。
    private func logBound(_ x: Double, upward: Bool) -> Double {
        if x == 0 { return -a }
        if !upward { return log1p(x) - cost(x) }
        let loss = a / x <= 1 - b ? cost(x) : 0
        return log(a) - log(b) - ProbabilityMath.halfLogTwoPi - log(x) / 2 + log(2 + 1 / x) - loss
    }

    func logSum(start: Double, upward: Bool) throws -> Double {
        if !upward && start <= 512 {
            var sum = -Double.infinity
            for i in 0...Int(start) { sum = ProbabilityMath.logAdd(sum, logMass(Double(i))) }
            return sum
        }
        let direction = upward ? 1.0 : -1.0, base = logMass(start)
        var x = start, span = 1.0, total = CompensatedSum()
        for _ in 0..<256 {
            if !upward {
                while span > max(1, x / 2) { span *= 0.5 }
            }
            let value = try block(from: x, direction: direction, span: span, base: base)
            total.add(value)
            x += direction * span
            let result = base + log(total.value)
            if x < 0 || logBound(x, upward: upward) < result - 38 { return result }
            span *= 2
        }
        throw ProbabilityError.didNotConverge("分枝過程尾端級數")
    }

    /// 平滑的長尾以倍增區段求和。用 Romberg 外插至「步長 1」的梯形和，
    /// 再補回半個首末項之差，因此求的是整數和；小區段直接逐項相加。
    private func block(from x: Double, direction d: Double, span: Double, base: Double) throws -> Double {
        func weight(_ t: Double) -> Double { exp(logMass(x + d * t) - base) }
        if span <= 128 { return compensatedSum((0..<Int(span)).lazy.map { weight(Double($0)) }) }
        let left = weight(0), right = weight(span)
        var previous = [span * (left + right) / 2]
        for level in 1...10 {
            let count = 1 << level, h = span / Double(count)
            var midpoint = CompensatedSum()
            for i in stride(from: 1, to: count, by: 2) { midpoint.add(weight(Double(i) * h)) }
            var row = [previous[0] / 2 + h * midpoint.value]
            for j in 1...level {
                let factor = (1 - 1 / (h * h)) / Double((1 << (2 * j)) - 1)
                row.append(row[j - 1] + factor * (row[j - 1] - previous[j - 1]))
            }
            let result = row[level] + (left - right) / 2
            if h == 1 || (level >= 5 && abs(row[level] - previous[level - 1]) <= 2e-14 * max(1, result)) {
                return result
            }
            previous = row
        }
        throw ProbabilityError.didNotConverge("分枝過程區段外插")
    }
}
