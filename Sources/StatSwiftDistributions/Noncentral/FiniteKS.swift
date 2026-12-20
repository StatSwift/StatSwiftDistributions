import Foundation

/// 以虛無分配的累積機率轉換為均勻樣本，樣本數固定。
struct FiniteKS: ContinuousLaw {
    let size: Int
    let n, lower: Double
    let twoSided: Bool

    init(_ size: Int, twoSided: Bool) throws {
        guard size > 0 else { throw ProbabilityError.invalidParameter("KS 樣本數") }
        guard size <= (twoSided ? 512 : 100_000) else { throw ProbabilityError.numerical("有限樣本 KS 樣本數") }
        self.size = size
        self.twoSided = twoSided
        n = Double(size)
        lower = twoSided ? 0.5 / n : 0
    }

    func logDensity(at x: Double) throws -> Double {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x < lower || x > 1 { return -.infinity }
        if size == 1 { return twoSided ? log(2.0) : 0 }
        if x == lower { return twoSided ? -.infinity : 0 }
        if x == 1 { return -.infinity }
        return try evaluate(x).density
    }

    func tails(at x: Double) throws -> ProbabilityTails {
        guard !x.isNaN else { throw ProbabilityError.invalidObservation("NaN") }
        if x <= lower { return .below }
        if x >= 1 { return .above }
        if size == 1 { return try ContinuousDistribution.uniform(lower: lower, upper: 1).tails(at: x) }
        return try evaluate(x).tails
    }

    func quantile(_ p: Double, upperTail: Bool) throws -> Double {
        try StatisticQuantile.solve(p, upperTail, lower: lower, upper: 1, start: -0.5 * log(n), tails: tails(at:))
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        let sample = try ProbabilityMath.draws(size) { rng.uniform() }.sorted()
        var maximum = 0.0
        for (i, u) in sample.enumerated() {
            maximum = max(maximum, Double(i + 1) / n - u)
            if twoSided { maximum = max(maximum, u - Double(i) / n) }
        }
        return maximum
    }

    private func evaluate(_ x: Double) throws -> (density: Double, tails: ProbabilityTails) {
        if x < 1 / n {
            if twoSided {
                let width = 2 * (x - lower)
                let value = DistributionFunctions.logGammaPositive(n + 1) + n * log(width)
                return try (value + log(2 * n) - log(width), .fromLog(value))
            }
            let value = log(x) + (n - 1) * log1p(x)
            return try (log1p(n * x) + (n - 2) * log1p(x), .fromLog(value))
        }
        if twoSided && x < 0.5 { return try crossing(x) }
        // x ≥ 1/2 時兩個方向的超越事件互斥。
        let (density, upper) = try smirnov(x)
        let adjustment = twoSided ? log(2.0) : 0
        return try (density + adjustment, .fromLog(upper + adjustment, upper: true))
    }

    /// Smirnov–Birnbaum–Tingey 有限和。第 j 項是參數 p = x+j/n 的二項機率乘 x/p。
    /// 直接微分各項取得密度，將指數提出後再以補償加總保留正負項的差。
    private func smirnov(_ x: Double) throws -> (Double, Double) {
        let y = 1 - x
        if y <= 1 / n { return (log(n) + (n - 1) * log1p(-x), n * log1p(-x)) }
        var scale = n * log1p(-x)
        var probability = CompensatedSum(1), derivative = CompensatedSum(n / y)
        for j in 1..<size {
            if j & 1023 == 0 { try Task.checkCancellation() }
            let a = Double(j), b = n - a
            let p = x + a / n, q = b / n - x
            if q <= 0 { break }
            let u = p < 0.5 ? log(p) : log1p(-q)
            let v = q < 0.5 ? log(q) : log1p(-p)
            let front = ProbabilityMath.betaFront(a, b, logX: u, logY: v)
            let term = front + log(n / (a * b)) + log(x) - u
            let slope = (n * x / q - (a / n) / x) / p
            if term > scale {
                let factor = exp(scale - term)
                probability = CompensatedSum(probability.value * factor)
                derivative = CompensatedSum(derivative.value * factor)
                scale = term
            }
            let weight = exp(term - scale)
            probability.add(weight)
            derivative.add(weight * slope)
        }
        guard derivative.value > 0 else { throw ProbabilityError.numerical("單側 KS 密度") }
        return (scale + log(derivative.value), scale + log(probability.value))
    }

    func moments() throws -> DistributionMoments {
        if size == 1 { return try .init((1 + lower) / 2, (1 - lower) * (1 - lower) / 12) }
        if twoSided { return try twoSidedMoments() }
        // 對單側存活函數逐項積分。變數 p = x+j/n，
        // 第 j 項的 r 階動差為 r/j 乘上 Beta(j,n−j+1) 高於 j/n 的 r 階超額動差。
        var mean = CompensatedSum(1 / (n + 1)), second = CompensatedSum(2 / (n + 1) / (n + 2))
        for j in 1..<size {
            if j & 1023 == 0 { try Task.checkCancellation() }
            let a = Double(j), b = n - a + 1
            let p = a / n, u = log(p), v = log1p(-p)
            let q = try ProbabilityMath.betaTails(a, b, logX: u, logY: v).upper
            let h = exp(ProbabilityMath.betaFront(a, b, logX: u, logY: v))
            mean.add((h - p * q) / (n + 1) / a)
            let excess = (a * (1 - p) + 2 * p * p) * q + (1 - 3 * p) * h
            second.add(2 * excess / (n + 1) / (n + 2) / a)
        }
        return try .init(mean.value, second.value - mean.value * mean.value)
    }

    private func twoSidedMoments() throws -> DistributionMoments {
        // 分段積分存活函數。將靠近左端、導數階數較低的分段點明確分開。
        var probabilities: [Double: Double] = [:]
        var remaining = 8_192, l = lower
        var mean = CompensatedSum(lower), second = CompensatedSum(lower * lower)
        func upper(_ x: Double) throws -> Double {
            if let p = probabilities[x] { return p }
            let p = try tails(at: x).upper
            probabilities[x] = p
            return p
        }
        var points = (2...min(8, 2 * size)).map { Double($0) / (2 * n) }
        points += [min(0.5, 4.5 / sqrt(n)), 0.5, 1]
        for r in points where r > l {
            let tolerance = 2e-13 / n
            let m = try StatisticIntegral.integrate(l, r, tolerance: tolerance, remaining: &remaining, upper)
            let s = try StatisticIntegral.integrate(l, r, tolerance: tolerance, remaining: &remaining) { x in
                try 2 * x * upper(x)
            }
            mean.add(m)
            second.add(s)
            l = r
            // 單調性給出兩個動差剩餘積分的共同上界。
            if try (1 - l * l) * upper(l) < tolerance { break }
        }
        return try .init(mean.value, second.value - mean.value * mean.value)
    }
}
