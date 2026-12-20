import Foundation

enum DiscreteMath {
    static let limit = CountDistribution.largestCount
    static let maxTerms = 1_000_000
    static let maxWork = 20_000_000

    static func checkIndex(_ k: Int) throws {
        guard (-limit...limit).contains(k) else {
            throw ProbabilityError.invalidObservation("無法區分相鄰整數")
        }
    }

    static func checkedLog(_ x: Double) throws -> Double {
        guard x <= 1e-10 else { throw ProbabilityError.numerical("離散分配對數機率") }
        return min(0, x)
    }

    /// log(1-exp(x))，x 接近零時保留差值。
    static func logComplement(_ x: Double) -> Double {
        x < -log(2.0) ? log1p(-exp(x)) : log(-expm1(x))
    }

    /// 取累積機率或存活機率中較有精度的一側差分。
    static func difference(_ before: ProbabilityTails, _ after: ProbabilityTails) throws -> Double {
        let x: Double, y: Double
        if after.logLower < before.logUpper {
            (x, y) = (after.logLower, before.logLower)
        } else {
            (x, y) = (before.logUpper, after.logUpper)
        }
        guard x > y else { throw ProbabilityError.numerical("相鄰整數的機率差") }
        return try checkedLog(x + logComplement(y - x))
    }

    /// 有界端點直接使用。無界端點向外倍增，直到括住指定的分位數。
    static func quantile(
        _ p: Double, upper: Bool, low: Int?, high: Int?,
        tails: (Int) throws -> ProbabilityTails
    ) throws -> Int {
        guard (0...1).contains(p) else { throw ProbabilityError.invalidParameter("分位機率") }
        if p == 0 || p == 1 {
            guard let endpoint = p == (upper ? 1 : 0) ? low : high else {
                throw ProbabilityError.numerical("無窮分位數")
            }
            return endpoint
        }
        let useUpper = p > 0.5 ? !upper : upper
        let target = p > 0.5 ? log1p(-p) : log(p)
        func below(_ x: Int) throws -> Bool {
            let t = try tails(x)
            return useUpper ? t.logUpper > target : t.logLower < target
        }
        var l = low ?? min(-1, high ?? -1)
        var h = high ?? max(1, low ?? 1)
        if low == nil {
            while try !below(l) {
                guard l > -limit else { throw ProbabilityError.numerical("整數分位數") }
                h = l
                l = max(-limit, l * 2)
            }
            l += 1
        }
        if high == nil {
            while try below(h) {
                guard h < limit else { throw ProbabilityError.numerical("整數分位數") }
                l = h + 1
                h = min(limit, h * 2)
            }
        }
        while l < h {
            let mid = l + (h - l) / 2
            if try below(mid) { l = mid + 1 } else { h = mid }
        }
        return l
    }

    /// 兩尾皆可用正項直接求和時，先算較短的一側；若其機率接近 1，改算另一側。
    static func directTails(
        upperFirst: Bool, sum: (Bool) throws -> Double
    ) throws -> ProbabilityTails {
        let first = try sum(upperFirst)
        if first <= -0.25 { return try .fromLog(first, upper: upperFirst) }
        return try .fromLog(checkedLog(sum(!upperFirst)), upper: !upperFirst)
    }

    /// 貝他－二項質量。先將三個 Γ 比值各自化為貝他函數，避免極大的階乘。
    static func betaBinomialLog(_ k: Int, _ n: Int, _ a: Double, _ b: Double) throws -> Double {
        func logCoefficient(_ x: Double, _ i: Int) -> Double {
            if i == 0 || x == 1 { return 0 }
            return DistributionFunctions.logBetaNormalizer(x, Double(i)) - log(Double(i))
        }
        if n > 1_000 && min(a, b) > 100 {
            // 中央附近改以同一成功率的二項質量與貝他密度比表示。
            let l = log(a + Double(k)), r = log(b + Double(n - k))
            let lp = -ProbabilityMath.softplus(r - l), lq = -ProbabilityMath.softplus(l - r)
            let base = CountDistribution.binomialMass(k, n, logP: lp, logQ: lq)
            let f = ProbabilityMath.betaFront(a, b, logX: lp, logY: lq)
            let g = ProbabilityMath.betaFront(a + Double(k), b + Double(n - k), logX: lp, logY: lq)
            return try checkedLog(base + f - g)
        }
        let value = logCoefficient(a, k) + logCoefficient(b, n - k) - logCoefficient(a + b, n)
        return try checkedLog(value)
    }

    /// 給定 X 服從貝他－二項分配，依序加總從 k 到端點的機率質量。
    static func betaBinomialTails(_ k: Int, _ n: Int, _ a: Double, _ b: Double) throws -> ProbabilityTails {
        if k < 0 { return .below }
        if k >= n { return .above }
        if a == b && k == n - k - 1 { return try .fromLog(-log(2.0)) }
        if a == 1 && b == 1 { return try FiniteDiscreteDistribution.uniform(lower: 0, upper: n).tails(at: k) }
        if a == 1 || b == 1 {
            // b=1 時 F(k)=B(n+1,a)/B(k+1,a)。a=1 時反轉支撐集即可套用。
            let x = a == 1 ? b : a
            let j = a == 1 ? n - k - 1 : k
            if n - j <= 1024 {
                let lp = -compensatedSum(((j + 1)...n).lazy.map { log1p(x / Double($0)) })
                return try .fromLog(lp, upper: a == 1)
            }
            let lp = DistributionFunctions.logBetaNormalizer(Double(j + 1), x)
                - DistributionFunctions.logBetaNormalizer(Double(n + 1), x)
            if lp < -0.01 || n - j > maxTerms && lp < -1e-6 { return try .fromLog(lp, upper: a == 1) }
        }
        return try directTails(upperFirst: k >= n - k - 1) { upper in
            let start = upper ? n - k - 1 : k
            let x = upper ? b : a, y = upper ? a : b
            var total = -Double.infinity
            // log P(i-1)/P(i)。每隔 256 項重新計算起點，限制長鏈的累積誤差。
            var term = 0.0
            for j in 0...min(maxTerms, start) {
                let i = start - j
                if j & 255 == 0 {
                    term = try betaBinomialLog(i, n, x, y)
                } else {
                    term += ProbabilityMath.logRatio(Double(i + 1), x + Double(i))
                    term += ProbabilityMath.logRatio(y + Double(n - i - 1), Double(n - i))
                }
                total = ProbabilityMath.logAdd(total, term)
                if i == 0 { return total }
                if x >= 1 && y >= 1 && term + log(Double(i)) < total - 38 { return total }
            }
            throw ProbabilityError.didNotConverge("貝他－二項尾端級數")
        }
    }
}
