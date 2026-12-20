import Foundation

/// X、Y 除以 2 後，給定獨立卜瓦松計數 J、K 即成為率為 1 的兩個獨立伽瑪。
struct NoncentralRatio {
    let a, b, leftRate, rightRate: Double
    let fisher: Bool

    init(_ a: Double, _ b: Double, _ left: Double, _ right: Double, fisher: Bool) throws {
        try ProbabilityMath.positive(a, b)
        guard left >= 0, left.isFinite, right >= 0, right.isFinite else {
            throw ProbabilityError.invalidParameter("卡方非中央參數")
        }
        self.a = a
        self.b = b
        self.leftRate = left / 2
        self.rightRate = right / 2
        self.fisher = fisher
    }

    private func coordinates(_ x: Double) -> (Double, Double) {
        if !fisher { return (log(x), log1p(-x)) }
        let odds = log(x) + ProbabilityMath.logRatio(a, b)
        return (-ProbabilityMath.softplus(-odds), -ProbabilityMath.softplus(odds))
    }

    func logDensity(_ x: Double) throws -> Double {
        if x < 0 || (!fisher && x > 1) { return -.infinity }
        if x == 0 {
            if a != 1 { return a < 1 ? .infinity : -.infinity }
            let atZero = log(b + rightRate) - leftRate
            return fisher ? atZero - log(b) : atZero
        }
        if !fisher && x == 1 {
            if b != 1 { return b < 1 ? .infinity : -.infinity }
            return log(a + leftRate) - rightRate
        }
        let (u, v) = coordinates(x)
        let front = try mixture(u, v, density: true).0
        return fisher ? front - log(x) : front - u - v
    }

    func tails(_ x: Double) throws -> ProbabilityTails {
        if x <= 0 { return .below }
        if x == .infinity || (!fisher && x >= 1) { return .above }
        let (u, v) = coordinates(x)
        let (p, q) = try mixture(u, v, density: false)
        return try .fromLog(min(p, q), upper: q < p)
    }

    /// 每一項都為正。內層遞增 J，外層遞增 K，保留兩尾各自的對數總和。
    /// 貝他核 H = x^A (1−x)^B / B(A,B) 滿足 H ≤ A I 與 H ≤ B (1−I)。
    /// I(A+1,B) = I(A,B) − H/A，故內層上尾的相鄰比至多為 1+B/A。
    private func mixture(_ u: Double, _ v: Double, density: Bool) throws -> (Double, Double) {
        let left = try NoncentralMixingWeights(leftRate), right = try NoncentralMixingWeights(rightRate)
        let x = exp(u), y = exp(v)
        var remaining = 2_000_000
        return try right.sum(bound: density ? a + leftRate : 1) { k in
            let shapeB = b + k
            let value = try left.sum(bound: density ? shapeB : 1) { j in
                remaining -= 1
                guard remaining >= 0 else { throw ProbabilityError.didNotConverge("雙非中央貝他混合級數") }
                let shapeA = a + j
                let growth = 1 + shapeB / shapeA
                if density {
                    let term = ProbabilityMath.betaFront(shapeA, shapeB, logX: u, logY: v)
                    return ((term, term), (x * growth, x * growth))
                }
                let t = try ProbabilityMath.betaTails(shapeA, shapeB, logX: u, logY: v)
                return ((t.logLower, t.logUpper), (1, growth))
            }
            // E[J g(J)] = 左率 × E[g(J+1)]。下尾隨 J 遞減，核的比值則為 x(1+B/A)。
            let extra = density ? leftRate * x : leftRate
            let growth = 1 + (a + extra) / shapeB
            if density {
                let ratio = y * (growth + extra / a)
                return (value, (ratio, ratio))
            }
            return (value, (growth, 1))
        }
    }

    func moments() throws -> DistributionMoments {
        if fisher { return try fisherMoments() }
        // 條件於 H = J + K 時，J 為二項分配。取較小的均值計算偏差，避免在 1 附近相消。
        let rate = leftRate + rightRate
        let mix = try NoncentralMixingWeights(rate)
        let p = rate == 0 ? 0 : leftRate / rate
        let q = rate == 0 ? 1 : rightRate / rate
        let reverse = a + leftRate > b + rightRate
        func conditional(_ h: Double) -> (mean: Double, variance: Double) {
            let total = a + b + h
            let l = (a + h * p) / total, r = (b + h * q) / total
            let variance = (l * r + (h / total) * p * q) / (total + 1)
            return (reverse ? r : l, variance)
        }
        let mean = try mix.expectation(bound: 1) { conditional($0).mean }
        let variance = try mix.expectation(bound: 1) { h in
            let item = conditional(h)
            let difference = item.mean - mean
            return item.variance + difference * difference
        }
        return try .init(reverse ? 1 - mean : mean, variance)
    }

    private func fisherMoments() throws -> DistributionMoments {
        guard b > 1 else { return try .init(nil, nil) }
        let meanX = 1 + leftRate / a, varianceX = (1 + 2 * (leftRate / a)) / a
        let mix = try NoncentralMixingWeights(rightRate)
        func conditionalMean(_ k: Double) -> Double { meanX * (b / (b - 1 + k)) }
        let mean = try mix.expectation(bound: conditionalMean(0), conditionalMean)
        guard b > 2 else { return try .init(mean, nil) }
        func conditionalVariance(_ k: Double) -> Double {
            let scale = b / (b - 1 + k)
            return scale * scale * (varianceX + (varianceX + meanX * meanX) / (b - 2 + k))
        }
        let maximum = conditionalVariance(0) + conditionalMean(0) * conditionalMean(0)
        let variance = try mix.expectation(bound: maximum) { k in
            let difference = conditionalMean(k) - mean
            return conditionalVariance(k) + difference * difference
        }
        return try .init(mean, variance)
    }

    func sample(using rng: inout SimulationRNG) throws -> Double {
        let j = try rng.poisson(rate: leftRate), k = try rng.poisson(rate: rightRate)
        let logX = try rng.logUnitGamma(a + Double(j))
        let logY = try rng.logUnitGamma(b + Double(k))
        let ratio = logX - logY
        if fisher { return try RandomMath.positive(exp(ratio + ProbabilityMath.logRatio(b, a))) }
        return try RandomMath.finite(RandomMath.logistic(ratio))
    }
}

/// 非中央卡方比值以卜瓦松變數混合，隨機預測變數的 R² 則以負二項變數混合。
struct NoncentralMixingWeights {
    private let rate, logRate: Double
    private let shape: Double?

    init(_ rate: Double) throws {
        guard rate < 100_000 else { throw ProbabilityError.didNotConverge("非中央分配卜瓦松級數") }
        self.rate = rate
        logRate = log(rate)
        shape = nil
    }

    init(shape: Double, failureProbability p: Double) throws {
        // 形狀至少為 1 時負二項機率的相鄰比不遞增。
        guard shape >= 1, p >= 0, p < 1 else { throw ProbabilityError.invalidParameter("負二項混合參數") }
        guard (shape - 1) * p / (1 - p) < 100_000 else { throw ProbabilityError.didNotConverge("R² 負二項級數") }
        rate = p
        logRate = log(p)
        self.shape = shape
    }

    private func logMass(_ j: Double) -> Double {
        if let shape {
            if j == 0 { return shape * log1p(-rate) }
            return ProbabilityMath.betaFront(j, shape, logX: logRate, logY: log1p(-rate)) - log(j)
        }
        return j == 0 ? -rate : ProbabilityMath.gammaFront(j, z: rate, logZ: logRate) - log(j)
    }

    private func nextRatio(_ j: Double) -> Double {
        if let shape { return rate * ((shape + j) / (j + 1)) }
        return rate / (j + 1)
    }

    /// 回呼提供兩個對數值和各自的相鄰比上界。每個上界在後續項中皆不遞增。
    /// 除了相鄰比，亦可用各項的共同上界乘上剩餘混合質量。
    func sum(
        bound: Double,
        _ term: (Double) throws -> ((Double, Double), (Double, Double))
    ) throws -> (Double, Double) {
        var first = -Double.infinity, second = -Double.infinity
        let logBound = log(bound)
        for index in 0..<100_000 {
            if index & 1023 == 0 { try Task.checkCancellation() }
            let j = Double(index)
            let ((a, b), (r, s)) = try term(j)
            guard a.isFinite && b.isFinite else { throw ProbabilityError.numerical("非中央貝他混合項") }
            if rate == 0 { return (a, b) }
            let weight = logMass(j)
            first = ProbabilityMath.logAdd(first, weight + a)
            second = ProbabilityMath.logAdd(second, weight + b)
            let ratio = nextRatio(j)
            if ratio >= 1 { continue }
            if logBound + weight + log(ratio) - log1p(-ratio) < min(first, second) - 38 { return (first, second) }
            func negligible(_ value: Double, _ sum: Double, _ factor: Double) -> Bool {
                let next = ratio * factor
                return next < 1 && weight + value + log(next) - log1p(-next) < sum - 38
            }
            if negligible(a, first, r) && negligible(b, second, s) { return (first, second) }
        }
        throw ProbabilityError.didNotConverge("卡方比值的混合級數")
    }

    /// 動差使用非負的條件期望。以其上界限制尚未計入的總量。
    func expectation(bound: Double, _ value: (Double) -> Double) throws -> Double {
        guard bound.isFinite else { throw ProbabilityError.numerical("非中央分配動差") }
        if rate == 0 { return value(0) }
        var result = CompensatedSum()
        for index in 0..<100_000 {
            if index & 1023 == 0 { try Task.checkCancellation() }
            let j = Double(index)
            let weight = logMass(j)
            result.add(exp(weight) * value(j))
            let ratio = nextRatio(j)
            if ratio < 1 && weight + log(ratio) - log1p(-ratio) + log(bound) < log(result.value) - 38 {
                return result.value
            }
        }
        throw ProbabilityError.didNotConverge("非中央分配動差")
    }
}
