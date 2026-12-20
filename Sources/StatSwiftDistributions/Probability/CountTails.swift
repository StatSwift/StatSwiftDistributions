import Foundation

extension CountDistribution {
    public func cdf(_ k: Int) throws -> Double { try tails(at: k).lower }

    public func tails(at k: Int) throws -> ProbabilityTails {
        let (lo,hi) = try bounds()
        if k < lo { return .below }
        if let hi, k >= hi { return .above }
        guard k <= Self.largestCount else { throw ProbabilityError.invalidObservation("無法區分相鄰整數") }
        let j = Double(k) + 1
        switch self {
        case .binomial(let n,let p):
            return try ProbabilityMath.betaTails(j, Double(n-k), logX: log(p), logY: log1p(-p)).reversed
        case .poisson(let rate):
            return try ProbabilityMath.gammaTails(j, z: rate, logZ: log(rate)).reversed
        case .negativeBinomial(let r,let p):
            return try ProbabilityMath.betaTails(r, j, logX: log(p), logY: log1p(-p))
        case .hypergeometric(let n,let m,let draws):
            let upper = Double(k) >= floor((Double(draws) + 1) * (Double(m) + 1) / (Double(n) + 2))
            let start = upper ? k + 1 : k
            let end = upper ? min(draws, m) : lo
            let l0 = try logProbability(of: start)
            var i = start, term = 1.0, total = CompensatedSum(1), iterations = 0
            // 從靠近眾數的一端往外加。相鄰項比值不增，尾端餘項可由幾何級數控制。
            while i != end {
                if iterations >= 1_000_000 { throw ProbabilityError.didNotConverge("超幾何尾端級數") }
                let r: Double
                if upper {
                    r = (Double(m - i) / Double(i + 1))
                        * (Double(draws - i) / Double(n - m - draws + i + 1))
                    i += 1
                } else {
                    r = (Double(i) / Double(m - i + 1))
                        * (Double(n - m - draws + i) / Double(draws - i + 1))
                    i -= 1
                }
                term *= r
                total.add(term)
                iterations += 1
                if r < 1 && term <= Double.ulpOfOne * total.value * (1 - r) { break }
            }
            return try .fromLog(l0 + log(total.value), upper: upper)
        }
    }

    /// 下尾取滿足 P(X ≤ k) ≥ p 的最小支撐點。上尾則用 P(X > k) ≤ p。
    /// 無界分配若要求正無窮分位數，回報無法用 Int 表示。
    public func quantile(_ p: Double, upperTail: Bool = false) throws -> Int {
        let (l,h) = try bounds()
        guard p >= 0, p <= 1 else { throw ProbabilityError.invalidParameter("分位機率") }
        if p == (upperTail ? 1 : 0) { return l }
        if p == (upperTail ? 0 : 1) {
            guard let h else { throw ProbabilityError.numerical("無窮分位數") }
            return h
        }
        let useUpper = p > 0.5 ? !upperTail : upperTail
        let target = p > 0.5 ? log1p(-p) : log(p)
        func below(_ k: Int) throws -> Bool {
            let v = try tails(at: k)
            return useUpper ? v.logUpper > target : v.logLower < target
        }
        var left = l, right = h ?? 1
        if h == nil {
            while try below(right) {
                guard right < Self.largestCount else { throw ProbabilityError.numerical("整數分位數") }
                left = right + 1
                right = min(right * 2, Self.largestCount)
            }
        }
        while left < right {
            let mid = left + (right - left) / 2
            if try below(mid) { left = mid + 1 } else { right = mid }
        }
        return left
    }
}
