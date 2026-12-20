import Foundation

enum StatisticQuantile {
    /// 在對數、對數勝算或反雙曲正弦尺度上求解，避免跨越數百個數量級時逐一倍增觀測值。
    static func solve(
        _ p: Double, _ upperTail: Bool, lower: Double = 0, upper: Double = .infinity,
        start: Double = 0, tails: (Double) throws -> ProbabilityTails
    ) throws -> Double {
        guard p >= 0, p <= 1 else { throw ProbabilityError.invalidParameter("分位機率") }
        if p == 0 { return upperTail ? upper : lower }
        if p == 1 { return upperTail ? lower : upper }
        let useUpper = p <= 0.5 ? upperTail : !upperTail
        let target = p <= 0.5 ? log(p) : log1p(-p)
        let largest = Double.greatestFiniteMagnitude
        func observation(_ u: Double) -> Double {
            if lower == -.infinity { return max(-largest, min(largest, sinh(u))) }
            if upper == .infinity { return min(largest, exp(u)) }
            if lower == -1 && upper == 1 { return tanh(0.5 * u) }
            let odds = exp(-abs(u))
            let distance = (upper - lower) * odds / (1 + odds)
            return u < 0 ? lower + distance : upper - distance
        }
        func difference(_ u: Double) throws -> Double {
            let t = try tails(observation(u))
            return useUpper ? target - t.logUpper : t.logLower - target
        }

        var l = start, r = start
        var fl = try difference(start), fr = fl
        if fl == 0 { return observation(start) }
        var step = 1.0
        for _ in 0..<16 {
            if fl < 0 && fr >= 0 { break }
            if fl >= 0 {
                r = l
                fr = fl
                l -= step
                fl = try difference(l)
                if observation(l) == -largest && fl > 0 { throw ProbabilityError.numerical("分位數下界") }
            } else {
                l = r
                fl = fr
                r += step
                fr = try difference(r)
                if observation(r) == largest && fr < 0 { throw ProbabilityError.numerical("分位數上界") }
            }
            step *= 2
        }
        guard fl < 0 && fr >= 0 else { throw ProbabilityError.didNotConverge("分位數的搜尋區間") }
        // 割線法連續兩次更新同側時，將對側殘差減半。定期改用二分法以保證區間縮小。
        var previous = 0
        for iteration in 0..<256 {
            if fr == 0 || observation(l).nextUp >= observation(r) { return observation(r) }
            var u = l + (r - l) * (-fl / (fr - fl))
            if !(l < u && u < r) || iteration % 5 == 4 { u = (l + r) / 2 }
            if u == l || u == r { return observation(r) }
            let f = try difference(u)
            if abs(f) <= 8 * Double.ulpOfOne * max(1, abs(target)) { return observation(u) }
            if f < 0 {
                l = u
                fl = f
                if previous == -1 { fr *= 0.5 }
                previous = -1
            } else {
                r = u
                fr = f
                if previous == 1 { fl *= 0.5 }
                previous = 1
            }
        }
        throw ProbabilityError.didNotConverge("分位數")
    }
}
