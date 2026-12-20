import Foundation

extension ProbabilityMath {
    /// 依非中央卡方的卜瓦松混合表示，先條件於 J，再用自由度 ν + 2J 的中央卡方。
    /// 分開累積兩尾，不先將極小的混合權重取指數。
    static func chiSquare(
        _ x: Double, _ df: Double, _ noncentrality: Double, density: Bool
    ) throws -> (Double, ProbabilityTails) {
        let a = df / 2, rate = noncentrality / 2, z = x / 2, lx = log(x), lz = lx - log(2.0)
        if rate == 0 {
            if density { return (gammaFront(a, z: z, logZ: lz) - lx, .below) }
            return (0, try gammaTails(a, z: z, logZ: lz))
        }
        let logRate = log(rate)
        var low = -Double.infinity, high = -Double.infinity, total = -Double.infinity
        var logWeight = -rate, negligible = 0
        for i in 0..<100_000 {
            if i & 1023 == 0 { try Task.checkCancellation() }
            let shape = a + Double(i)
            let small: Bool
            if density {
                let term = logWeight + gammaFront(shape, z: z, logZ: lz) - lx
                total = logAdd(total, term)
                small = term < total - 40
            } else {
                let tails = try gammaTails(shape, z: z, logZ: lz)
                let p = logWeight + tails.logLower, q = logWeight + tails.logUpper
                low = logAdd(low, p)
                high = logAdd(high, q)
                small = p < low - 40 && q < high - 40
            }
            negligible = small && Double(i) > rate ? negligible + 1 : 0
            if negligible >= 8 {
                if density { return (total, .below) }
                return (0, try .fromLog(min(low,high), upper: high < low))
            }
            // 每 64 步從對數階乘重新定錨，避免大非中央參數的首項累積捨入。
            let j = Double(i + 1)
            if (i + 1).isMultiple(of: 64) {
                logWeight = gammaFront(j, z: rate, logZ: logRate) - log(j)
            } else { logWeight += logRate - log(j) }
        }
        throw ProbabilityError.didNotConverge("非中央卡方混合級數")
    }
}
