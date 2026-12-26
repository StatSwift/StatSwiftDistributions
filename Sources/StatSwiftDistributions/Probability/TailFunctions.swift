import Foundation

extension ProbabilityMath {
    /// 標準常態。過遠的上尾先捨去主要指數項再展開，避免 erfc 捨入成零。
    static func normalTails(_ x: Double) throws -> ProbabilityTails {
        let z = abs(x)
        let tail: Double
        if z < 26 {
            tail = log(0.5 * erfc(z / sqrt(2)))
        } else {
            // DLMF 7.12.1。此區間採前 12 個修正項已足夠。
            var sum = 1.0, term = 1.0
            for k in 1...12 {
                term *= -Double(2 * k - 1) / z / z
                sum += term
                if abs(term) < Double.ulpOfOne { break }
            }
            tail = -0.5 * z * z - log(z) - halfLogTwoPi + log(sum)
        }
        return try .fromLog(tail, upper: x >= 0)
    }

    /// 標準常態落在以 midpoint 為中心、寬 w 的區間內的對數機率。
    /// 寬度極小時直接展開常態密度的積分，避免相近的兩個常態尾機率相減。
    static func normalInterval(_ midpoint: Double, _ w: Double, _ logW: Double) throws -> Double {
        let z = abs(midpoint)
        if w * (1 + z) < 0.002 {
            let zz = z * z, ww = w * w
            let term = (zz - 1) / 24 + ww * (zz * zz - 6 * zz + 3) / 1_920
            return logW - 0.5 * zz - halfLogTwoPi + log1p(ww * term)
        }
        let first = try normalTails(z - w / 2).logUpper
        let last = try normalTails(z + w / 2).logUpper
        return first + RandomMath.logComplement(last - first)
    }

    /// 正規化不完全伽瑪函數。下尾以正項級數計算，上尾採連分數。
    /// DLMF 8.7.3、8.9.2。z 由極小乘積而來時另保留 logZ。
    static func gammaTails(_ shape: Double, z: Double, logZ: Double) throws -> ProbabilityTails {
        if logZ == -.infinity { return .below }
        if z == .infinity { return .above }
        if shape == 1 {
            return z == 0 ? try .fromLog(logZ) : try .fromLog(-z, upper: true)
        }
        let base = gammaFront(shape, z: z, logZ: logZ)
        let accuracy = 4 * Double.ulpOfOne
        if z < shape + 1 && !(shape < 0.05 && z >= 0.1) {
            var term = 1.0, sum = CompensatedSum()
            for i in 1...100_000 {
                term *= z / (shape + Double(i))
                sum.add(term)
                if term <= accuracy * (1 + sum.value) {
                    let p: Double
                    if shape < 0.05 {
                        // 在 a 接近零時把級數改寫成以 z^a / Γ(1+a) 為首項的交錯級數。
                        var s = CompensatedSum(), factor = 1.0
                        for j in 1...200 {
                            factor *= -z / Double(j)
                            let add = factor * (shape / (shape + Double(j)))
                            s.add(add)
                            if abs(add) <= accuracy * abs(s.value) { break }
                        }
                        p = shape * logZ - logGammaOnePlus(shape) + log1p(s.value)
                    } else {
                        p = base - log(shape) + log1p(sum.value)
                    }
                    return try .fromLog(p)
                }
            }
        } else {
            var b = z + 1 - shape
            var c = 1e290, d = 1 / guardSmall(b), value = d
            for i in 1...100_000 {
                let f = Double(i), a = f * (shape - f)
                b += 2
                d = 1 / guardSmall(b + a * d)
                c = guardSmall(b + a / c)
                let ratio = c * d
                value *= ratio
                if abs(ratio - 1) <= accuracy {
                    return try .fromLog(base + log(value), upper: true)
                }
            }
        }
        throw ProbabilityError.didNotConverge("不完全伽瑪函數")
    }

    static func logGammaOnePlus(_ x: Double) -> Double {
        if x > 0.001 { return DistributionFunctions.logGammaPositive(1 + x) }
        // log Γ(1+x) = −γx + Σ (−x)^k ζ(k)/k。
        var polynomial = 1.0173430619844492 / 6
        polynomial = -1.03692775514337 / 5 + x * polynomial
        polynomial = 1.0823232337111381 / 4 + x * polynomial
        polynomial = -1.2020569031595942 / 3 + x * polynomial
        polynomial = .pi * .pi / 12 + x * polynomial
        return x * (-0.5772156649015329 + x * polynomial)
    }

    /// 對數 x 與 log(1−x) 分開傳入，使 t、F、二項分配等共用同一實作。
    static func betaTails(_ a: Double, _ b: Double, logX: Double, logY: Double) throws -> ProbabilityTails {
        if logX == -.infinity { return .below }
        if logY == -.infinity { return .above }
        if a == b && logX == logY { return try .fromLog(-log(2.0)) }
        if a == 1 {
            if logY == 0 { return try .fromLog(log(b) + logX) }
            return try .fromLog(b * logY, upper: true)
        }
        if b == 1 {
            if logX == 0 { return try .fromLog(log(a) + logY, upper: true) }
            return try .fromLog(a * logX)
        }
        guard (a + b).isFinite else { throw ProbabilityError.numerical("貝他形狀和") }
        let swap = logX - logY > log1p(a) - log1p(b)
        let x = exp(swap ? logY : logX)
        let front = betaFront(a, b, logX: logX, logY: logY)
        let first = swap ? b : a, second = swap ? a : b
        if x >= 0.875 && first >= 16 {
            let lx = swap ? logY : logX
            let y = lx == 0 ? exp(swap ? logX : logY) : -expm1(lx)
            let den = try betaLogDenominator(first, second, x, y)
            return try .fromLog(front - den, upper: swap)
        }
        let cf = try betaFraction(first, second, x)
        return try .fromLog(front + log(cf) - log(first), upper: swap)
    }

    /// x^a (1−x)^b / B(a,b) 的對數。形狀很大時以偏差項消掉相反的大數。
    static func betaFront(_ a: Double, _ b: Double, logX: Double, logY: Double) -> Double {
        if min(a,b) < 10 { return a * logX + b * logY + DistributionFunctions.logBetaNormalizer(a,b) }
        let s = a + b
        let u = logX + log1p(b / a), v = logY + log1p(a / b)
        let constant = 0.5 * (log(a) + log(b) - log(s)) - halfLogTwoPi
            + correction(s) - correction(a) - correction(b)
        if abs(u) < 0.5 && abs(v) < 0.5 {
            return constant - a * logRemainder(expm1(u)) - b * logRemainder(expm1(v))
        }
        return constant + (a * u + b * v)
    }

    // DLMF 8.17.22–23。逐對更新偶、奇兩項的連分數。
    private static func betaFraction(_ a: Double, _ b: Double, _ x: Double) throws -> Double {
        var c = 1.0, d = 1 / guardSmall(1 - (a + b) / (a + 1) * x)
        var value = d
        for i in 1...100_000 {
            let k = Double(i), s = a + 2 * k
            let even = (k / (s - 1)) * ((b - k) / s) * x
            d = 1 / guardSmall(1 + even * d)
            c = guardSmall(1 + even / c)
            value *= c * d
            let odd = -((a + k) / s) * ((a + b + k) / (s + 1)) * x
            d = 1 / guardSmall(1 + odd * d)
            c = guardSmall(1 + odd / c)
            let ratio = c * d
            value *= ratio
            if abs(ratio - 1) <= 4 * Double.ulpOfOne { return value }
        }
        throw ProbabilityError.didNotConverge("不完全貝他函數")
    }

    // DLMF 8.17.22–23。取奇數階收斂分數。先合併 1 和接近 −1 的奇數項，
    // 把差寫成 y = 1−x 的多項式，避免以已捨入至 1 的 x 相減。
    // 回傳 log(a / cf)，cf 是一般路徑 betaFraction 的值。
    private static func betaLogDenominator(
        _ a: Double, _ b: Double, _ x: Double, _ y: Double
    ) throws -> Double {
        // 將每個分母乘 a/scale，每個分子乘其平方。以 sqrt(b) 控制乘積量級。
        let scale = sqrt(max(1, b))
        let delta = (-b).addingProduct(a + b, y)
        let initial = (a / (a + 1)) * ((delta + 1) / scale)
        var value = initial, c = initial, d = 0.0
        for i in 1...100_000 {
            let k = Double(i), s = a + 2 * k
            // 1 + d₂ₖ + d₂ₖ₊₁，公分母 s+1。
            let extra = (2 * k * x) * ((b - k) / (s - 1))
            let denominator = (a / (s + 1)) * ((delta + (1 + 2 * k) + extra) / scale)
            // −d₂ₖ₋₁ d₂ₖ。分別作除法，避免計算 a²。
            let r = (a / (s - 1)) * x
            let pair = ((a + k - 1) / (s - 2)) * ((a + b + k - 1) / s)
            let numerator = (k / scale) * ((b - k) / scale) * (r * r) * pair
            if numerator == 0 { break }
            d = 1 / guardSmall(denominator.addingProduct(numerator, d))
            c = guardSmall(denominator + numerator / c)
            let ratio = c * d
            value *= ratio
            if abs(ratio - 1) <= 4 * Double.ulpOfOne { break }
            if i == 100_000 { throw ProbabilityError.didNotConverge("不完全貝他函數") }
        }
        guard value.isFinite, value > 0 else { throw ProbabilityError.numerical("不完全貝他函數") }
        return log(value) + log(scale)
    }
}
